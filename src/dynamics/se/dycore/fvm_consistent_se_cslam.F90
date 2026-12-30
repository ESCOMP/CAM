#define FVM_TIMERS .FALSE.
module fvm_consistent_se_cslam
  use shr_kind_mod,           only: r8=>shr_kind_r8
  use dimensions_mod,         only: nc, nhe, nlev, ntrac, np, nhr, nhc, ngpc, ns, nht
  use dimensions_mod,         only: irecons_tracer
  use control_mod,            only: cslam_q_filter
  use cam_abortutils,         only: endrun
  use cam_logfile,            only: iulog

  use se_dyn_time_mod,        only: timelevel_t
  use element_mod,            only: element_t
  use fvm_control_volume_mod, only: fvm_struct
  use hybrid_mod,             only: hybrid_t, config_thread_region, get_loop_ranges
  use perf_mod,               only: t_startf, t_stopf
  use fvm_filter_mod,         only: apply_cslam_q_filter_del4
  implicit none
  private
  save

  real (kind=r8),parameter       , private :: eps=1.0e-14_r8
  !
  ! halo-cell stencil visited on each element side by large_courant_number_increment;
  ! shared with swept_flux and with the level-trigger scan in run_consistent_se_cslam,
  ! which must test exactly the cells the increment visits for the level mask to be
  ! bit-for-bit
  !
  integer, dimension(4), parameter, private :: imin_side = (/1   ,0   ,1   ,1   /)
  integer, dimension(4), parameter, private :: imax_side = (/nc  ,nc  ,nc  ,nc+1/)
  integer, dimension(4), parameter, private :: jmin_side = (/1   ,1   ,0   ,1   /)
  integer, dimension(4), parameter, private :: jmax_side = (/nc+1,nc  ,nc  ,nc  /)
  public :: run_consistent_se_cslam
contains
  !
  !**************************************************************************************
  !
  ! Consistent CSLAM-SE algorithm documented in
  !
  ! Lauritzen et al. (2017): CAM-SE-CSLAM: Consistent finite-volume transport with
  !                          spectral-element dynamics. Mon. Wea. Rev.
  !
  !
  !**************************************************************************************
  !
  subroutine run_consistent_se_cslam(elem,fvm,hybrid,dt_fvm,tl,nets,nete,hvcoord,&
       ghostbufQnhc,ghostbufQnhcdp,ghostBufQ1, ghostBufFlux,kminp,kmaxp)
    ! ---------------------------------------------------------------------------------
    use fvm_mod               , only: fill_halo_fvm, fill_halo_fvm_levmask, use_lc_levmask
    use fvm_reconstruction_mod, only: reconstruction
    use spmd_utils            , only: mpi_integer, mpi_max
    use fvm_analytic_mod      , only: gauss_points
    use edge_mod              , only: ghostpack, ghostunpack
    use edgetype_mod          , only: edgebuffer_t
    use bndry_mod             , only: ghost_exchange, bndry_exchange_start, bndry_exchange_finish
    use hybvcoord_mod         , only: hvcoord_t
    use constituents          , only: qmin
    use dimensions_mod        , only: large_Courant_incr,irecons_tracer_lev
    use thread_mod            , only: vert_num_threads, omp_set_max_active_levels
    implicit none
    type (element_t)      , intent(inout) :: elem(:)
    type (fvm_struct), target     , intent(inout) :: fvm(:)
    type (hybrid_t)       , intent(in)    :: hybrid   ! distributed parallel structure (shared)
    type (TimeLevel_t)    , intent(in)    :: tl              ! time level struct
    type (hvcoord_t)      , intent(in)    :: hvcoord
    integer               , intent(in)    :: nets  ! starting thread element number (private)
    integer               , intent(in)    :: nete  ! ending thread element number   (private)
    real (kind=r8)        , intent(in)    :: dt_fvm
    type (EdgeBuffer_t)   , intent(inout) :: ghostbufQnhc,ghostbufQnhcdp,ghostBufQ1, ghostBufFlux
    integer               , intent(in)    :: kminp,kmaxp

    !high-order air density reconstruction
    real (kind=r8) :: ctracer(irecons_tracer,1-nhe:nc+nhe,1-nhe:nc+nhe,ntrac)
    real (kind=r8) :: inv_dp_area(nc,nc,nlev)
    type (hybrid_t) :: hybridnew

    real (kind=r8), dimension(ngpc) :: gsweights, gspts

    logical :: llimiter(ntrac)
    integer :: i,j,k,ie,itr,kptr,q
    integer :: kmin_jet_local,kmax_jet_local
    integer :: kmin,kmax
    integer :: ir
    integer :: kblk               ! total number of vertical levels per thread
    integer :: klev               ! total number of vertical levels in the JET region
    integer :: region_num_threads
    logical :: inJetCall
    logical :: ActiveJetThread

    !
    ! level-masked large-Courant fill: lev_trig/lev_mask are shared across the
    ! vertical threads (each thread writes its own disjoint level range)
    !
    integer :: lev_trig(nlev)
    integer :: lev_mask(nlev)
    integer :: iside_lc, nmask_lc, ierr_lc

    real(r8), pointer :: fcube(:,:,:,:)
    real(r8), pointer :: spherecentroid(:,:,:)

    llimiter = .true.

    inJetCall = .false.
    if(((kminp .ne. 1) .or. (kmaxp .ne. nlev)) .and. vert_num_threads>1) then
       write(iulog,*)'WARNING: deactivating vertical threading for JET region call'
       inJetCall = .true.
       region_num_threads = 1
    else
       region_num_threads = vert_num_threads
    endif

    call omp_set_max_active_levels(2)
    !$OMP PARALLEL NUM_THREADS(region_num_threads), DEFAULT(SHARED), &
    !$OMP PRIVATE(hybridnew,kblk,ie,k,kmin,gspts,inv_dp_area,itr), &
    !$OMP PRIVATE(kmin_jet_local,kmax,kmax_jet_local,kptr,q,ctracer,ActiveJetThread), &
    !$OMP PRIVATE(i,j,fcube,spherecentroid,gsweights,klev,iside_lc,nmask_lc,ierr_lc)

    call gauss_points(ngpc,gsweights,gspts) !set gauss points/weights
    gspts = 0.5_r8*(gspts+1.0_r8) !shift location so in [0:1] instead of [-1:1]

    if(inJetCall) then
      ! ===============================================================================
      ! if this is the reduced Jet region call then do not thread over the vertical....
      ! Just use the number of vertical levels that were passed into subroutine
      ! ===============================================================================
      hybridnew = config_thread_region(hybrid,'serial')
      kmin = kminp
      kmax = kmaxp
    else
      hybridnew = config_thread_region(hybrid,'vertical')
      call get_loop_ranges(hybridnew,kbeg=kmin,kend=kmax)
    endif

    kblk = kmax-kmin+1
    !
    ! dp is exchanged on its own (small) buffer: only the dp halo is needed
    ! for the swept-area/displacement work below, so the (large) tracer halo
    ! exchange is posted asynchronously and completed right before
    ! reconstruction, its first consumer. Pure reordering of data movement:
    ! identical values arrive in identical places (bit-for-bit).
    !
    if(FVM_TIMERS) call t_startf('fvm:before_Qnhc')
    do ie=nets,nete
       do k=kmin,kmax
          elem(ie)%sub_elem_mass_flux(:,:,:,k) = dt_fvm*elem(ie)%sub_elem_mass_flux(:,:,:,k)*fvm(ie)%dp_ref_inverse(k)
          fvm(ie)%dp_fvm(1:nc,1:nc,k)          =         fvm(ie)%dp_fvm (1:nc,1:nc,k)*fvm(ie)%dp_ref_inverse(k)
       end do
       kptr = kmin-1
       call ghostpack(ghostbufQnhcdp,fvm(ie)%dp_fvm(1-nhc:nc+nhc,1-nhc:nc+nhc,kmin:kmax)   ,kblk,      kptr,ie)
    end do
    if(FVM_TIMERS) call t_stopf('fvm:before_Qnhc')
    if(FVM_TIMERS) call t_startf('fvm:ghost_exchange:Qnhcdp')
    call ghost_exchange(hybridnew,ghostbufQnhcdp,location='ghostbufQnhcdp')
    if(FVM_TIMERS) call t_stopf('fvm:ghost_exchange:Qnhcdp')
    if(FVM_TIMERS) call t_startf('fvm:pack_Qnhc_tracers')
    do ie=nets,nete
       kptr = kmin-1
       do q=1,ntrac
          call ghostpack(ghostbufQnhc,fvm(ie)%c(1-nhc:nc+nhc,1-nhc:nc+nhc,kmin:kmax,q),kblk,kptr,ie)
          kptr = kptr + nlev
       enddo
    end do
    if(FVM_TIMERS) call t_stopf('fvm:pack_Qnhc_tracers')
    call bndry_exchange_start(hybridnew,ghostbufQnhc,location='ghostbufQnhc')
    if(FVM_TIMERS) call t_startf('fvm:orthogonal_swept_areas')
    do ie=nets,nete
      do k=kmin,kmax
        fvm(ie)%se_flux    (1:nc,1:nc,:,k) = elem(ie)%sub_elem_mass_flux(:,:,:,k)
      end do
      kptr = kmin-1
      call ghostunpack(ghostbufQnhcdp, fvm(ie)%dp_fvm(1-nhc:nc+nhc,1-nhc:nc+nhc,kmin:kmax)   , kblk      ,kptr,ie)
      do k=kmin,kmax
        call compute_displacements_for_swept_areas (fvm(ie),fvm(ie)%dp_fvm(:,:,k),k,gsweights,gspts)
      end do
      kptr = 4*(kmin-1)
      call ghostpack(ghostBufFlux, fvm(ie)%se_flux(:,:,:,kmin:kmax),4*kblk,kptr,ie)
    end do

    call ghost_exchange(hybridnew,ghostBufFlux,location='ghostBufFlux')

    do ie=nets,nete
      kptr = 4*(kmin-1)
      call ghostunpack(ghostBufFlux, fvm(ie)%se_flux(:,:,:,kmin:kmax),4*kblk,kptr,ie)
      do k=kmin,kmax
         call ghost_flux_unpack(fvm(ie),fvm(ie)%se_flux(:,:,:,k))
      end do
    enddo

    if(FVM_TIMERS) call t_stopf('fvm:orthogonal_swept_areas')
    !
    ! complete the tracer halo exchange and unpack (first consumer is the
    ! reconstruction below)
    !
    if(FVM_TIMERS) call t_startf('fvm:ghost_exchange:Qnhc')
    call bndry_exchange_finish(hybridnew,ghostbufQnhc,location='ghostbufQnhc')
    if(FVM_TIMERS) call t_stopf('fvm:ghost_exchange:Qnhc')
    if(FVM_TIMERS) call t_startf('fvm:unpack_Qnhc_tracers')
    do ie=nets,nete
       kptr = kmin-1
       do q=1,ntrac
          call ghostunpack(ghostbufQnhc, fvm(ie)%c(1-nhc:nc+nhc,1-nhc:nc+nhc,kmin:kmax,q),kblk,kptr,ie)
          kptr = kptr + nlev
       enddo
    enddo
    if(FVM_TIMERS) call t_stopf('fvm:unpack_Qnhc_tracers')
    do ie=nets,nete
       ! Intel compiler version 2023.0.0 on derecho had significant slowdown on subroutine interface without
       ! these pointers.
      fcube => fvm(ie)%c(:,:,:,:)
      spherecentroid => fvm(ie)%spherecentroid(:,1-nhe:nc+nhe,1-nhe:nc+nhe)
      do k=kmin,kmax
         if(FVM_TIMERS) call t_startf('FVM:tracers_reconstruct')
         call reconstruction(fcube,nlev,k,&
             ctracer(:,:,:,:),irecons_tracer,llimiter,ntrac,&
             nc,nhe,nhr,nhc,nht,ns,nhr+(nhe-1),&
             fvm(ie)%jx_min,fvm(ie)%jx_max,fvm(ie)%jy_min,fvm(ie)%jy_max,&
             fvm(ie)%cubeboundary,fvm(ie)%halo_interp_weight,fvm(ie)%ibase,&
             spherecentroid,&
             fvm(ie)%recons_metrics,fvm(ie)%recons_metrics_integral,&
             fvm(ie)%rot_matrix,fvm(ie)%centroid_stretch,&
             fvm(ie)%vertex_recons_weights,fvm(ie)%vtx_cart,&
             irecons_tracer_lev(k))
         if(FVM_TIMERS) call t_stopf('FVM:tracers_reconstruct')
         if(FVM_TIMERS) call t_startf('fvm:swept_flux')
         call swept_flux(elem(ie),fvm(ie),k,ctracer,irecons_tracer_lev(k),gsweights,gspts)
         if(FVM_TIMERS) call t_stopf('fvm:swept_flux')
      end do
    end do
    !
    !***************************************
    !
    ! Large Courant number increment
    !
    !***************************************
    !
    ! In the jet region the effective Courant number
    ! in the cslam trajectory algorithm can be > 1
    ! (by up to 20%) in CAM
    !
    ! We limit the trajectories to < 1 but in this step
    ! we do a piecewise constant update for the
    ! amount of mass for which the Courant number is >1
    !
    !
    if (large_Courant_incr) then
      if(FVM_TIMERS) call t_startf('fvm:fill_halo_fvm:large_Courant')
      ! Every thread applies the increment to its own level block (kmin:kmax), so every thread is now active.
      ActiveJetThread = .true.
      ! Determine the extent of the JET that is owned by this thread
      kmin_jet_local = max(1,kmin)
      kmax_jet_local = min(nlev,kmax)
      klev = nlev
      if (use_lc_levmask) then
        !
        ! Restrict the halo fill and the increment to levels with leftover
        ! se_flux > eps anywhere on the globe (in the 93-level MT
        ! configurations typically ~16 levels: the mesospheric and
        ! tropospheric jets). Bit-for-bit: the increment is an exact no-op
        ! on every other level, and nothing else reads this 1-ring refresh
        ! before the next full exchange. The mask must be global so packed
        ! buffer offsets agree pairwise (nlev-integer Allreduce).
        !
!$OMP BARRIER
!$OMP MASTER
        lev_trig(:) = 0
!$OMP END MASTER
!$OMP BARRIER
        do ie=nets,nete
          do k=kmin_jet_local,kmax_jet_local
            levscan: do iside_lc=1,4
              do j=jmin_side(iside_lc),jmax_side(iside_lc)
                do i=imin_side(iside_lc),imax_side(iside_lc)
                  if (fvm(ie)%se_flux(i,j,iside_lc,k)>eps) then
                    ! each vertical thread owns a disjoint level range, so
                    ! no two threads ever write the same k
                    lev_trig(k) = 1
                    exit levscan
                  end if
                end do
              end do
            end do levscan
          end do
        end do
!$OMP BARRIER
!$OMP MASTER
        ! the dynamics communicator: dynamics may run on a subset of ranks (se_npes)
        call mpi_allreduce(lev_trig,lev_mask,nlev,mpi_integer,mpi_max,hybrid%par%comm,ierr_lc)
!$OMP END MASTER
!$OMP BARRIER
        nmask_lc = sum(lev_mask)
        if (nmask_lc > 0) then
          call fill_halo_fvm_levmask(ghostbufQ1,elem,fvm,hybridnew,nets,nete,lev_mask,&
               kmin_jet_local,kmax_jet_local,active=ActiveJetThread)
        end if
      else
        !
        ! Below lc_mask_ntrac_min tracers the masked fill's fixed per-call cost
        ! (trigger scan, Allreduce, chunked pack) exceeds its wire savings (see
        ! fvm_mod): exchange all levels, exactly as before the level-masked fill
        ! was added.
        !
        call fill_halo_fvm(ghostbufQ1,elem,fvm,hybridnew,nets,nete,1,kmin_jet_local,kmax_jet_local,klev,active=ActiveJetThread)
      end if
      if(FVM_TIMERS) call t_stopf('fvm:fill_halo_fvm:large_Courant')
      if(FVM_TIMERS) call t_startf('fvm:large_Courant_number_increment')
      if (use_lc_levmask) then
        if (ActiveJetThread .and. nmask_lc > 0) then
          do k=kmin_jet_local,kmax_jet_local
            if (lev_mask(k) == 1) then
              do ie=nets,nete
                call large_courant_number_increment(fvm(ie),k)
              end do
            end if
          end do
        end if
      else if (ActiveJetThread) then
        do k=kmin_jet_local,kmax_jet_local
          do ie=nets,nete
            call large_courant_number_increment(fvm(ie),k)
          end do
        end do
      end if
      if(FVM_TIMERS) call t_stopf('fvm:large_Courant_number_increment')
    end if

    if(FVM_TIMERS) call t_startf('fvm:end_of_reconstruct_subroutine')
    !
    ! element loop outermost and tracer loop outside the level loop so that
    ! each tracer sub-array of fvm%c is walked as one contiguous stream;
    ! values and per-element operation order are unchanged (bit-for-bit)
    !
    do ie=nets,nete
      do k=kmin,kmax
        do j=1,nc
          do i=1,nc
            inv_dp_area(i,j,k) = 1.0_r8/fvm(ie)%dp_fvm(i,j,k)
          end do
        end do
      end do

      do itr=1,ntrac
        do k=kmin,kmax
          do j=1,nc
            do i=1,nc
              ! convert to mixing ratio
              fvm(ie)%c(i,j,k,itr) = fvm(ie)%c(i,j,k,itr)*inv_dp_area(i,j,k)
              ! remove round-off undershoots
              fvm(ie)%c(i,j,k,itr) = MAX(fvm(ie)%c(i,j,k,itr),qmin(itr))
            end do
          end do
        end do
      end do
      !
      ! convert to dp and scale back dp
      !
      do k=kmin,kmax
        fvm(ie)%dp_fvm(1:nc,1:nc,k) = fvm(ie)%dp_fvm(1:nc,1:nc,k)*fvm(ie)%dp_ref(k)*fvm(ie)%inv_area_sphere
#ifdef waccm_debug
        do j=1,nc
          do i=1,nc
            fvm(ie)%CSLAM_gamma(i,j,k,1) = MAXVAL(fvm(ie)%CSLAM_gamma(i,j,k,:))
          end do
        end do
#endif
        elem(ie)%sub_elem_mass_flux(:,:,:,k)=0
      end do
    end do
    if(FVM_TIMERS) call t_stopf('fvm:end_of_reconstruct_subroutine')
    if (cslam_q_filter) then
      if(FVM_TIMERS) call t_startf('fvm:cslam_q_filter')
      call apply_cslam_q_filter_del4(fvm, hybridnew, nets, nete, kmin, kmax, dt_fvm, &
           limiter=.true., xdiff=.true.)
      if(FVM_TIMERS) call t_stopf('fvm:cslam_q_filter')
    end if
    !$OMP END PARALLEL
    call omp_set_max_active_levels(1)
  end subroutine run_consistent_se_cslam

  subroutine swept_flux(elem,fvm,ilev,ctracer,irecons_tracer_actual,gsweights,gspts)
    use fvm_analytic_mod      , only: get_high_order_weights_over_areas
    implicit none
    type (element_t) , intent(in)   :: elem
    type (fvm_struct), intent(inout):: fvm
    integer          , intent(in) :: ilev, irecons_tracer_actual
    real (kind=r8), intent(inout) :: ctracer(irecons_tracer,1-nhe:nc+nhe,1-nhe:nc+nhe,ntrac)
    real (kind=r8), dimension(ngpc), intent(in) :: gsweights, gspts
    integer, parameter :: num_area=5, num_sides=4, imin= 0, imax=nc+1
    real (kind=r8)    , dimension(0:7       , imin:imax,imin:imax,num_sides) :: displ
    integer (kind=r8) , dimension(1:2,11    , imin:imax,imin:imax,num_sides) :: base_vec
    real (kind=r8)    , dimension(1:2, 6    , imin:imax,imin:imax,num_sides) :: base_vtx
    integer                  , dimension(2,num_area, imin:imax,imin:imax,num_sides) :: idx
    real (kind=r8)    , dimension(imin:imax,imin:imax,num_sides)             :: mass_flux_se
    real (kind=r8)    , dimension(irecons_tracer,num_area) :: weights
    real (kind=r8)                     :: gamma
    integer :: i,j,iside,iarea,iw

    integer, parameter :: num_seg_max=5
    REAL(KIND=r8), dimension(2,num_seg_max,num_area) :: x, dx, x_static, dx_static
    integer             , dimension(num_area)               :: num_seg, num_seg_static
    REAL(KIND=r8), dimension(2,8) :: x_start, dgam_vec
    REAL(KIND=r8) :: gamma_max, displ_first_guess

    REAL(KIND=r8) :: flux,flux_tracer(ntrac),w

    REAL(KIND=r8), dimension(num_area) :: dp_area

    real (kind=r8) :: dp(1-nhc:nc+nhc,1-nhc:nc+nhc)

    logical :: tl1,tl2,tr1,tr2


    integer :: iseg, iseg_tmp,flowcase,ii,jj,itr

    call define_swept_areas(fvm,ilev,displ,base_vec,base_vtx,idx)

    mass_flux_se(1:nc,1:nc,1:4)  = -elem%sub_elem_mass_flux(1:nc,1:nc,1:4,ilev)
    mass_flux_se(0   ,1:nc,2  )  =  elem%sub_elem_mass_flux(1   ,1:nc,4  ,ilev)
    mass_flux_se(nc+1,1:nc,4  )  =  elem%sub_elem_mass_flux(nc  ,1:nc,2  ,ilev)
    mass_flux_se(1:nc,0   ,3  )  =  elem%sub_elem_mass_flux(1:nc,1   ,1  ,ilev)
    mass_flux_se(1:nc,nc+1,1  )  =  elem%sub_elem_mass_flux(1:nc,nc  ,3  ,ilev)
    !
    ! prepare for air/tracer update
    !
    dp = fvm%dp_fvm(1-nhc:nc+nhc,1-nhc:nc+nhc,ilev)
    fvm%dp_fvm(1:nc,1:nc,ilev) = fvm%dp_fvm(1:nc,1:nc,ilev)*fvm%area_sphere
    do itr=1,ntrac
      fvm%c(1:nc,1:nc,ilev,itr) = fvm%c(1:nc,1:nc,ilev,itr)*fvm%dp_fvm(1:nc,1:nc,ilev)
      do j=1-nhe,nc+nhe
        do i=1-nhe,nc+nhe
          ctracer(1:irecons_tracer_actual,i,j,itr) = &
               ctracer(1:irecons_tracer_actual,i,j,itr)*dp(i,j)
        end do
      end do
    end do

    do iside=1,4
      do j=jmin_side(iside),jmax_side(iside)
        do i=imin_side(iside),imax_side(iside)
           !DO NOT USE MASS_FLUX_SE AS THRESHOLD - THRESHOLD CONDITION MUST BE CONSISTENT WITH
           !THE ONE USED IN DEFINE_SWEPT_AREAS
!          if (mass_flux_se(i,j,iside)>eps) then
          if (fvm%se_flux(i,j,iside,ilev)>eps) then
            !
            !        ||             ||
            !  tl1   ||             || tr1
            !        ||             ||
            !  =============================
            !        ||             ||
            !  tl2   ||             || tr2
            !        ||             ||
            !
            tl1 = displ(3,i,j,iside)<0.0_r8.and.displ(6,i,j,iside).ge.0.0_r8 !departure point in tl1 quadrant
            tl2 = displ(6,i,j,iside)<0.0_r8.and.displ(7,i,j,iside)   >0.0_r8 !departure point in tl2 quadrant
            tr1 = displ(2,i,j,iside)<0.0_r8.and.displ(4,i,j,iside).ge.0.0_r8 !departure point in tr1 quadrant
            tr2 = displ(4,i,j,iside)<0.0_r8.and.displ(5,i,j,iside)   >0.0_r8 !departure point in tr2 quadrant

            !
            ! pathological cases
            !
            !        |  ||           ||                      ||           ||
            !        |  ||-----------||                      ||-----------||
            !        |  ||           ||                      ||           ||
            !  ================================     =================================
            !           ||           ||                   |  ||           ||
            !  ---------||           ||             ------|--||           ||
            !           ||           ||                   |  ||           ||
            !
            !                tl1=tl1.or.tl2
            !                tr1=tr1.or.tr2
            !                tl1=displ(3,i,j,iside)<0.0_r8.and..not.(tl1.and.tl2)
            !                tr1=displ(2,i,j,iside)<0.0_r8.and..not.(tr1.and.tr2)

            num_seg=-1; num_seg_static=-1 !initialization
            if (.not.tl1.and..not.tl2.and..not.tr1.and..not.tr2) then
              flowcase=0
              !
              !        ||             ||                 ||             ||                ||             ||
              !        ||  *       *  ||                 ||  *----------*                 |*----------*  ||
              !        || /         \ ||                 || /           ||                ||           \ ||
              !        ||/           \||                 ||/            ||                ||            \||
              !  =============================     =============================     =============================
              !        ||             ||                 ||             ||                ||             ||
              !
              !
              call define_area3_center (i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                   num_seg_static,x_start, dgam_vec,fvm%se_flux(i,j,iside,ilev),displ_first_guess)

              gamma=1.0_r8!fvm%se_flux(i,j,iside,ilev)
              gamma_max = fvm%displ_max(i,j,iside)/displ_first_guess
            else
              if (tl1.and.tr1) then
                flowcase=1
                !
                !
                !  tl1   ||             || tr1             ||             ||                ||             ||
                !     *--||-------------||--*           *--||-------------||                ||-------------||--*
                !      \ ||             || /             \ ||             ||\              /||             || /
                !       \||             ||/               \||             || \            / ||             ||/
                !  =============================     =========================*===     ==*==========================
                !        ||             ||                 ||             ||                ||             ||
                !
                call define_area2           (i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static,&
                     num_seg, num_seg_static,x_start, dgam_vec,displ_first_guess)
                call define_area3_left_right(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static,&
                     num_seg, num_seg_static,x_start, dgam_vec)
                call define_area4           (i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static,&
                     num_seg, num_seg_static,x_start, dgam_vec)
                gamma=1.0_r8
                gamma_max = fvm%displ_max(i,j,iside)/displ_first_guess
              else if (tl1.and..not.tr1.and..not.tr2) then
                flowcase=2
                !
                !        ||             ||                 ||             ||                ||             ||
                !     *--||----------*  ||                /||----------*  ||             *--||-------------*
                !      \ ||           \ ||               / ||           \ ||              \ ||             ||
                !       \||            \||              /  ||            \||               \||             ||
                !  =============================     ==*==========================     =============================
                !        ||             ||                 ||             ||                ||             ||
                !
                call define_area2     (i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg, num_seg_static,&
                     x_start, dgam_vec,displ_first_guess)
                call define_area3_left(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg, num_seg_static,&
                     x_start, dgam_vec)
                gamma=1.0_r8
                gamma_max = fvm%displ_max(i,j,iside)/displ_first_guess
              else if (tr1.and..not.tl1.and..not.tl2) then !displ(3).ge.0.0_r8) then
                flowcase=3
                !
                !        ||  *----------||--*              ||  *----------||\                *-------------||--*
                !        || /           || /               || /           || \              ||             || /
                !        ||/            ||/                ||/            ||  \             ||             ||/
                !  =============================     ==========================*==     =============================
                !        ||             ||                 ||             ||                ||             ||
                !        ||             ||                 ||             ||                ||             ||
                !        ||             ||                 ||             ||                ||             ||
                !
                call define_area3_right(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg, &
                     num_seg_static, x_start, dgam_vec)
                call define_area4      (i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg, &
                     num_seg_static, x_start, dgam_vec,displ_first_guess)
                gamma=1.0_r8
                gamma_max = fvm%displ_max(i,j,iside)/displ_first_guess
              else if (tl2.and..not.tr1.and..not.tr2) then !displ(2).ge.0.0_r8) then
                flowcase=4
                !
                !        ||----------*  ||                 ||-------------*
                !       /||           \ ||                /||             ||
                !      / ||            \||               / ||             ||
                !  ===/=========================     ===/=========================
                !     | /||             ||              | /||             ||
                !     |/ ||             ||              |/ ||             ||
                !     *  ||             ||              *  ||             ||
                !
                call define_area1_area2(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,x_start, dgam_vec)
                call define_area3_left (i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,&
                     x_start, dgam_vec,displ_first_guess)
                gamma = 1.0_r8
                gamma_max = fvm%displ_max(i,j,iside)/displ_first_guess
              else if (tr2.and..not.tl1.and..not.tl2) then !displ(3).ge.0.0_r8) then
                flowcase=5
                !                case(5)
                !
                !
                !        ||  *-----2----||
                !        || /1         3||\
                !        ||/      4     || \
                !  =============================
                !        ||             ||\ |
                !        ||             || \|
                !        ||             ||  *
                !
                call define_area3_right(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,x_start, dgam_vec)
                call define_area4_area5(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,x_start, dgam_vec,displ_first_guess)
                gamma=1.0_r8
                gamma_max = fvm%displ_max(i,j,iside)/displ_first_guess
              else if (tl2.and.tr1.and..not.tr2) then
                flowcase=6
                !                case(6)
                !
                !
                !        ||-------------||--*
                !       /||             || /
                !      / ||             ||/
                !  ===/=========================
                !     | /||             ||
                !     |/ ||             ||
                !     *  ||             ||
                !
                !
                call define_area1_area2     (i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,x_start, dgam_vec)
                call define_area3_left_right(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,x_start, dgam_vec)
                call define_area4           (i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,x_start, dgam_vec,displ_first_guess)

                gamma=1.0_r8
                gamma_max = fvm%displ_max(i,j,iside)/displ_first_guess
              else if (tr2.and.tl1.and..not.tl2) then
                flowcase=7
                !                case(7)
                !
                !
                !     *--||-------------||
                !      \ ||             ||\
                !       \||             || \
                !  =============================
                !        ||             ||\ |
                !        ||             || \|
                !        ||             ||  *
                !
                !
                call define_area2           (i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,x_start, dgam_vec,displ_first_guess)
                call define_area3_left_right(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,x_start, dgam_vec)
                call define_area4_area5     (i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,x_start, dgam_vec)
                gamma =  1.0_r8
                gamma_max = fvm%displ_max(i,j,iside)/displ_first_guess
              else if (tl2.and.tr2) then
                flowcase=8
                !                case(8)
                !
                !
                !        ||-------------||
                !       /||             ||\
                !      / ||             || \
                !  =============================
                !     | /||             ||\ |
                !     |/ ||             || \|
                !     *  ||             ||  *
                !
                !
                !
                !
                !
                call define_area1_area2     (i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,x_start, dgam_vec)
                call define_area3_left_right(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,x_start, dgam_vec)
                call define_area4_area5     (i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg,&
                     num_seg_static,x_start, dgam_vec,displ_first_guess)
                gamma =  1.0_r8
                gamma_max = fvm%displ_max(i,j,iside)/displ_first_guess
              else
                call endrun('ERROR - unknown flow case')
              end if
            end if
            !
            ! iterate to get flux area
            !
            if(FVM_TIMERS) call t_startf('fvm:swept_area:get_gamma')
            do iarea=1,num_area
              dp_area(iarea) = dp(idx(1,iarea,i,j,iside),idx(2,iarea,i,j,iside))
            end do
            call get_flux_segments_area_iterate(x,x_static,dx_static,dx,x_start,dgam_vec,num_seg,num_seg_static,&
                 num_seg_max,num_area,dp_area,flowcase,gamma,mass_flux_se(i,j,iside),0.0_r8,gamma_max,          &
                 gsweights,gspts,ilev)
            if(FVM_TIMERS) call t_stopf('fvm:swept_area:get_gamma')
            !
            ! pack segments for high-order weights computation
            !
            do iarea=1,num_area
              do iseg=1,num_seg_static(iarea)
                iseg_tmp=num_seg(iarea)+iseg
                x (:,iseg_tmp,iarea)  = x_static (:,iseg,iarea)
                dx(:,iseg_tmp,iarea)  = dx_static(:,iseg,iarea)
              end do
              num_seg(iarea)=num_seg(iarea)+MAX(0,num_seg_static(iarea))
            end do
            !
            ! compute higher-order weights
            !
            if(FVM_TIMERS) call t_startf('fvm:swept_area:get_high_order_w')
            call get_high_order_weights_over_areas(x,dx,num_seg,num_seg_max,num_area,weights,ngpc,&
                 gsweights, gspts,irecons_tracer)
            if(FVM_TIMERS) call t_stopf('fvm:swept_area:get_high_order_w')
            !
            !**************************************************
            !
            ! remap air and tracers
            !
            !**************************************************
            !
            if(FVM_TIMERS) call t_startf('fvm:swept_area:remap')
            flux=0.0_r8; flux_tracer=0.0_r8
            do iarea=1,num_area
              if (num_seg(iarea)>0) then
                ii=idx(1,iarea,i,j,iside); jj=idx(2,iarea,i,j,iside)
                flux=flux+weights(1,iarea)*dp(ii,jj)
                !
                ! tracer loop outermost so the inner loop reads ctracer(1:irecons,ii,jj,itr)
                ! contiguously; per-tracer accumulation order (iarea, then iw ascending)
                ! is unchanged, so this is bit-for-bit
                !
                do itr=1,ntrac
                   do iw=1,irecons_tracer_actual
                      flux_tracer(itr) = flux_tracer(itr)+weights(iw,iarea)*ctracer(iw,ii,jj,itr)
                   end do
                end do
              end if
            end do
            fvm%se_flux(i,j,iside,ilev) = mass_flux_se(i,j,iside)-flux

            fvm%dp_fvm(i  ,j  ,ilev        ) = fvm%dp_fvm(i  ,j  ,ilev        )-flux
            fvm%     c(i  ,j  ,ilev,1:ntrac) = fvm%     c(i  ,j  ,ilev,1:ntrac)-flux_tracer(1:ntrac)
            !
            ! update flux in nearest neighbor cells
            !
            if (iside==1) then
              fvm%dp_fvm(i,j-1,ilev        ) = fvm%dp_fvm(i,j-1,ilev        )+flux
              fvm%     c(i,j-1,ilev,1:ntrac) = fvm%     c(i,j-1,ilev,1:ntrac)+flux_tracer(1:ntrac)
            end if
            if (iside==2) then
              fvm%dp_fvm(i+1,j,ilev        ) = fvm%dp_fvm(i+1,j,ilev        )+flux
              fvm%     c(i+1,j,ilev,1:ntrac) = fvm%     c(i+1,j,ilev,1:ntrac)+flux_tracer(1:ntrac)
            end if
            if (iside==3) then
              fvm%dp_fvm(i,j+1,ilev        ) = fvm%dp_fvm(i,j+1,ilev        )+flux
              fvm%     c(i,j+1,ilev,1:ntrac) = fvm%     c(i,j+1,ilev,1:ntrac)+flux_tracer(1:ntrac)
            end if
            if (iside==4) then
              fvm%dp_fvm(i-1,j,ilev        ) = fvm%dp_fvm(i-1,j,ilev        )+flux
              fvm%     c(i-1,j,ilev,1:ntrac) = fvm%     c(i-1,j,ilev,1:ntrac)+flux_tracer(1:ntrac)
            end if
            if(FVM_TIMERS) call t_stopf('fvm:swept_area:remap')
          end if
        end do
      end do
    end do
  end subroutine swept_flux


  subroutine large_courant_number_increment(fvm,ilev)
    implicit none
    type (fvm_struct), intent(inout):: fvm
    integer          , intent(in) :: ilev

    integer, parameter :: num_sides=4, imin= 0, imax=nc+1


    integer :: i,j,iside,itr
    logical :: init_done
    real (kind=r8)    :: flux,flux_tracer(ntrac)
    real (kind=r8), dimension(0:nc+1,0:nc+1)      :: inv_dp_area
    real (kind=r8), dimension(0:nc+1,0:nc+1,ntrac):: c_tmp

    init_done = .false.
    do iside=1,4
      do j=jmin_side(iside),jmax_side(iside)
        do i=imin_side(iside),imax_side(iside)
          if (fvm%se_flux(i,j,iside,ilev)>eps) then
            ! Snapshot pre-increment state on first use; must precede fvm%c/dp_fvm updates
            if (.not. init_done) then
              inv_dp_area = 1.0_r8/fvm%dp_fvm(0:nc+1,0:nc+1,ilev)
              c_tmp       = fvm%c(0:nc+1,0:nc+1,ilev,1:ntrac)
              init_done   = .true.
            end if
            flux = fvm%se_flux(i,j,iside,ilev)
#ifdef waccm_debug
            if (i>0.and.j>0.and.i<nc+1.and.j<nc+1) then
               fvm%CSLAM_gamma(i,j,ilev,iside) = fvm%CSLAM_gamma(i,j,ilev,iside)+&
                    fvm%se_flux(i,j,iside,ilev)*inv_dp_area(i,j)
            end if
#endif

            do itr=1,ntrac
              flux_tracer(itr) = fvm%se_flux(i,j,iside,ilev)*c_tmp(i,j,itr)*inv_dp_area(i,j)
            end do
            fvm%dp_fvm(i  ,j  ,ilev        ) = fvm%dp_fvm(i  ,j  ,ilev        )-flux
            fvm%     c(i  ,j  ,ilev,1:ntrac) = fvm%     c(i  ,j  ,ilev,1:ntrac)-flux_tracer(1:ntrac)
            !
            ! update flux in nearest neighbor cells
            !
            if (iside==1) then
              fvm%dp_fvm(i,j-1,ilev        ) = fvm%dp_fvm(i,j-1,ilev        )+flux
              fvm%     c(i,j-1,ilev,1:ntrac) = fvm%     c(i,j-1,ilev,1:ntrac)+flux_tracer(1:ntrac)
            end if
            if (iside==2) then
              fvm%dp_fvm(i+1,j,ilev        ) = fvm%dp_fvm(i+1,j,ilev        )+flux
              fvm%     c(i+1,j,ilev,1:ntrac) = fvm%     c(i+1,j,ilev,1:ntrac)+flux_tracer(1:ntrac)
            end if
            if (iside==3) then
              fvm%dp_fvm(i,j+1,ilev        ) = fvm%dp_fvm(i,j+1,ilev        )+flux
              fvm%     c(i,j+1,ilev,1:ntrac) = fvm%     c(i,j+1,ilev,1:ntrac)+flux_tracer(1:ntrac)
            end if
            if (iside==4) then
              fvm%dp_fvm(i-1,j,ilev        ) = fvm%dp_fvm(i-1,j,ilev        )+flux
              fvm%     c(i-1,j,ilev,1:ntrac) = fvm%     c(i-1,j,ilev,1:ntrac)+flux_tracer(1:ntrac)
            end if
          end if
        end do
      end do
    end do
  end subroutine large_courant_number_increment

  subroutine ghost_flux_unpack(fvm,var)
    use control_mod, only : neast, nwest, seast, swest
    implicit none
    type (fvm_struct), intent(inout) :: fvm
    real(kind=r8)                    :: var(1-nhe:nc+nhe,1-nhe:nc+nhe,4)

    integer :: i,j,ishft
    !
    ! rotate coordinates if needed
    !
    if (fvm%cubeboundary.NE.0) then
      do j=1-nhe,nc+nhe
        do i=1-nhe,nc+nhe
          ishft = NINT(fvm%flux_orient(2,i,j))
          var(i,j,1:4) = cshift(var(i,j,1:4),shift=ishft)
        end do
      end do
      !
      ! non-existent cells in physical space - necessary?
      !
      if (fvm%cubeboundary==nwest) then
        var(1-nhe:0,nc+1 :nc+nhe,:) = 0.0_r8
      else if (fvm%cubeboundary==swest) then
        var(1-nhe:0,1-nhe:0     ,:) = 0.0_r8
      else if (fvm%cubeboundary==neast) then
        var(nc+1 :nc+nhe,nc+1 :nc+nhe,:) = 0.0_r8
      else if (fvm%cubeboundary==seast) then
        var(nc+1 :nc+nhe,1-nhe:0,:) = 0.0_r8
      end if
    end if
  end subroutine ghost_flux_unpack

  subroutine compute_displacements_for_swept_areas(fvm,cair,k,gsweights,gspts)
    use dimensions_mod, only: large_Courant_incr
    implicit none
    type (fvm_struct), intent(inout)     :: fvm
    integer, intent(in) :: k
    real (kind=r8)      :: cair(1-nhc:nc+nhc,1-nhc:nc+nhc) !high-order air density reconstruction
    real (kind=r8), dimension(ngpc), intent(in) :: gsweights, gspts
    !
    !   flux iside 1                     flux iside 3                    flux iside 2       flux iside 4
    !
    !   |          |                     |  ---1--> |                    |    --2-->|       |--1-->    |
    !  -4----------3-   /\              -4----------3-                  -4----------3-     -4----------3-   ||
    !   |          |   /||\              |\\\\\\\\\\|    ||              |   |\\\\\\|       |\\\\\\|   |
    !   |  --2-->  |    || dv(1)         |\\\\\\\\\\|    ||              |   |\\\\\\|       |\\\\\\|   |
    !   |----------|    ||               |----------|    || dv(3)        |   |\\\\\\|       |\\\\\\|   |
    !   |\\\\\\\\\\|    ||               | <--2---  |   \||/             |   |\\\\\\|       |\\\\\\|   |
    !   |\\\\\\\\\\|    ||               |          |    \/              |   |\\\\\\|       |\\\\\\|   |
    !  -1----------2-                   -1----------2-                  -1----------2-     -1----------2-
    !   |  <--1--  |                     |          |                    |    <--1--|       |<--2--
    !
    !                                                                     /                          \
    !   line-integral                                                    <==========         =========>
    !   from vertex 2                                                     \  dv(2)              dv(4)/
    !   to 1
    !
    !   Note vertical
    !   lines have
    !   zero line-
    !   integral!
    !
    integer               :: i,j,iside,ix
    integer, parameter :: num_area=1, num_seg_max=2
    REAL(KIND=r8), dimension(2,num_seg_max,num_area,4,nc,nc) :: x_static, dx_static
    REAL(KIND=r8), dimension(2,num_seg_max,num_area,4,nc,nc) :: x, dx
    REAL(KIND=r8), dimension(2,num_seg_max,num_area)         :: x_tmp, dx_tmp
    integer             , dimension(              num_area,4      ) :: num_seg, num_seg_static
    REAL(KIND=r8), dimension(2,8,                   4,nc,nc) :: x_start, dgam_vec
    REAL(KIND=r8), dimension(num_area) :: dp_area
    integer, dimension(4) :: flowcase
    REAL(KIND=r8)  :: gamma(4), flux_se

    num_seg_static(1,1) =  1; num_seg(1,1) = 1; flowcase(1) = -1
    num_seg_static(1,2) =  0; num_seg(1,2) = 2; flowcase(2) = -2
    num_seg_static(1,3) =  1; num_seg(1,3) = 1; flowcase(3) = -1
    num_seg_static(1,4) =  0; num_seg(1,4) = 2; flowcase(4) = -4

    do j=1,nc
       do i=1,nc
          do ix=1,2
             iside=1;
             x_static (ix,1,1,iside,i,j) = fvm%vtx_cart(2,ix,i,j)
             dx_static(ix,1,1,iside,i,j) = fvm%vtx_cart(1,ix,i,j)-fvm%vtx_cart(2,ix,i,j)
             x_start  (ix,1,  iside,i,j) = fvm%vtx_cart(1,ix,i,j)
             x_start  (ix,2,  iside,i,j) = fvm%vtx_cart(2,ix,i,j)
             dgam_vec (ix,1,  iside,i,j) = fvm%vtx_cart(4,ix,i,j)-fvm%vtx_cart(1,ix,i,j)
             !
             ! compute first guess
             !
             gamma(iside)                       = 0.5_r8
             x        (ix,1,1,iside,i,j) = x_start(ix,1,iside,i,j)+gamma(iside)*dgam_vec(ix,1,iside,i,j)
             dx       (ix,1,1,iside,i,j) = -dx_static(ix,1,1,iside,i,j)
             !
             ! side 2
             !
             iside=2;
             x_start  (ix,1,  iside,i,j) = fvm%vtx_cart(2,ix,i,j)
             x_start  (ix,2,  iside,i,j) = fvm%vtx_cart(3,ix,i,j)
             dgam_vec (ix,1,  iside,i,j) = fvm%vtx_cart(1,ix,i,j)-fvm%vtx_cart(2,ix,i,j)
             x        (ix,1,1,iside,i,j) = x_start(ix,1,iside,i,j)
             !
             ! compute first guess - gamma=1
             !
             gamma(iside)                       = 0.5_r8
             dx       (ix,1,1,iside,i,j) =  gamma(iside)*dgam_vec (ix,1,  iside,i,j)
             x        (ix,2,1,iside,i,j) =  x_start(ix,2,iside,i,j)+gamma(iside)*dgam_vec(ix,1,iside,i,j)
             dx       (ix,2,1,iside,i,j) = -gamma(iside)*dgam_vec (ix,1,  iside,i,j)
             !
             ! side 3
             !
             iside=3;
             x_static (ix,1,1,iside,i,j) = fvm%vtx_cart(4,ix,i,j)
             dx_static(ix,1,1,iside,i,j) = fvm%vtx_cart(3,ix,i,j)-fvm%vtx_cart(4,ix,i,j)
             x_start  (ix,1,  iside,i,j) = fvm%vtx_cart(3,ix,i,j)
             x_start  (ix,2,  iside,i,j) = fvm%vtx_cart(4,ix,i,j)
             dgam_vec (ix,1,  iside,i,j) = fvm%vtx_cart(2,ix,i,j)-fvm%vtx_cart(3,ix,i,j)
             !
             ! compute first guess - gamma(iside)=1
             !
             gamma(iside)                       = 0.5_r8
             x        (ix,1,1,iside,i,j) = x_start(ix,1,iside,i,j)+gamma(iside)*dgam_vec(ix,1,iside,i,j)
             dx       (ix,1,1,iside,i,j) = -dx_static(ix,1,1,iside,i,j)
             !
             ! side 4
             !
             iside=4;
             x_start  (ix,1,  iside,i,j) = fvm%vtx_cart(1,ix,i,j)
             x_start  (ix,2,  iside,i,j) = fvm%vtx_cart(4,ix,i,j)
             dgam_vec (ix,1,  iside,i,j) = fvm%vtx_cart(2,ix,i,j)-fvm%vtx_cart(1,ix,i,j)
             x        (ix,2,1,iside,i,j) = x_start(ix,2,iside,i,j)
             !
             ! compute first guess - gamma(iside)=1
             !
             gamma(iside)                       = 0.5_r8
             dx       (ix,2,1,iside,i,j) =  gamma(iside)*dgam_vec (ix,1,  iside,i,j)
             x        (ix,1,1,iside,i,j) =  x_start(ix,1,iside,i,j)+gamma(iside)*dgam_vec(ix,1,iside,i,j)
             dx       (ix,1,1,iside,i,j) = -gamma(iside)*dgam_vec (ix,1,  iside,i,j)
          end do
       end do
    end do

!    do k=1,nlev
      do j=1,nc
        do i=1,nc
          dp_area = cair(i,j)
          do iside=1,4
            flux_se = -fvm%se_flux(i,j,iside,k)
            if (flux_se>eps) then
              gamma(iside)=0.5_r8
              !
              ! this copying is necessary since get_flux_segments_area_iterate change x and dx
              !
              x_tmp (:,1:num_seg(1,iside),:)=x (:,1:num_seg(1,iside),:,iside,i,j)
              dx_tmp(:,1:num_seg(1,iside),:)=dx(:,1:num_seg(1,iside),:,iside,i,j)
              call get_flux_segments_area_iterate(&
                   x_tmp(:,:,:),x_static(:,:,:,iside,i,j),dx_static(:,:,:,iside,i,j),dx_tmp(:,:,:),&
                   x_start(:,:,iside,i,j),dgam_vec(:,:,iside,i,j),num_seg(:,iside),num_seg_static(:,iside),&
                   num_seg_max,num_area,dp_area,flowcase(iside),gamma(iside),flux_se,0.0_r8,1.0_r8,        &
                   gsweights,gspts,k)
              fvm%se_flux(i,j,iside,k) = ABS(SUM(gamma(iside)*dgam_vec(:,1,iside,i,j)))
#ifdef waccm_debug
              fvm%CSLAM_gamma(i,j,k,iside) = gamma(iside)
#endif
              if (gamma(iside)>1._r8) then
                 if (.not.large_Courant_incr) then
                    write(iulog,*) 'ERROR in CSLAM: local Courant number is >1: gamma=',gamma(iside),' k=',k
                    call endrun('ERROR in CSLAM: local Courant number is > 1; set namelist se_large_Courant_incr=.true. ')
                 endif
                gamma(iside)=1.0_r8-eps
              end if
            else
              fvm%se_flux(i,j,iside,k) = 0.0_r8
#ifdef waccm_debug
              fvm%CSLAM_gamma(i,j,k,iside) = 0.0_r8
#endif
            end if
          enddo
        end do
      end do
!    end do
  end subroutine compute_displacements_for_swept_areas



  subroutine get_flux_segments_area_iterate(x,x_static,dx_static,dx,x_start,dgam_vec,num_seg,num_seg_static,&
       num_seg_max,num_area,c,flow_case,gamma,flux,gamma_min,gamma_max,gsweights,gspts,ilev)
    implicit none
    integer                                                , intent(in)    :: num_area, num_seg_max
    REAL(KIND=r8), dimension(2,num_seg_max,num_area), intent(in)    :: x_static, dx_static
    REAL(KIND=r8), dimension(2,num_seg_max,num_area), intent(inout) :: x, dx
    integer             , dimension(num_area              ), intent(in) :: num_seg, num_seg_static
    REAL(KIND=r8), dimension(2,8)                   , intent(in) :: x_start, dgam_vec
    REAL(KIND=r8)                                   , intent(inout) :: gamma
    REAL(KIND=r8)                                   , intent(in) :: flux,gamma_min,gamma_max
    integer                                                , intent(in) :: flow_case,ilev

    real (kind=r8), dimension(num_area)             , intent(in) :: c
    real (kind=r8), dimension(ngpc)                 , intent(in) :: gsweights, gspts

    real (kind=r8)                                :: flux_static
    real (kind=r8)                                :: weight_area(num_area), xtmp(2), xtmp2(2)
    real (kind=r8)                                :: gamma1, gamma2, gamma3, dgamma, f1, f2

    real (kind=r8), dimension(  ngpc  ) :: xq,yq
    real (kind=r8), dimension(  ngpc,1) :: F !linear

    real (kind=r8) :: xq2,xq2i, rho, rhoi, yrh, w_static(num_area)

    integer :: iseg,iarea,iter,ipt
    integer, parameter :: iter_max=40
    logical :: lexit_after_one_more_iteration

    lexit_after_one_more_iteration = .false.
    !
    ! compute static line-integrals (not necessary to recompute them for every iteration)
    !
    flux_static = 0.0_r8
    w_static    = 0.0_r8
    weight_area = 0.0_r8
    do iarea=1,num_area
       do iseg=1,num_seg_static(iarea)

!rck vector directive needed here
!DIR$ SIMD
          do ipt=1,ngpc
             xq(ipt) = x_static(1,iseg,iarea)+dx_static(1,iseg,iarea)*gspts(ipt)! create quadrature point locations
             yq(ipt) = x_static(2,iseg,iarea)+dx_static(2,iseg,iarea)*gspts(ipt)
             F(ipt,1) = yq(ipt)/(SQRT(1.0_r8+xq(ipt)*xq(ipt) + yq(ipt)*yq(ipt))*(1.0_r8+xq(ipt)*xq(ipt)))! potential ! potential
          enddo
          weight_area(iarea) = weight_area(iarea)+sum(gsweights(:)*F(:,1))*0.5_r8*dx_static(1,iseg,iarea) !integral
       end do
       w_static(iarea)= weight_area(iarea)
       flux_static = flux_static+weight_area(iarea)*c(iarea)      !add to swept flux
    end do
    !
    ! initilization
    !
    gamma1=0.0_r8; f1=-flux   ! zero flux guess 1
    !
    ! compute flux integrals of first guess passed to subroutine
    !
    gamma2=gamma
    f2 = 0.0_r8
    weight_area=w_static
    do iarea=1,num_area
       do iseg=1,num_seg(iarea)
!rck vector directive needed here
!DIR$ SIMD
          do ipt=1,ngpc
             xq(ipt)  = x(1,iseg,iarea)+dx(1,iseg,iarea)*gspts(ipt)! create quadrature point locations
             yq(ipt)  = x(2,iseg,iarea)+dx(2,iseg,iarea)*gspts(ipt)
             xq2      =  xq(ipt)*xq(ipt)
             xq2i     =  1.0_r8/(1.0_r8+xq2)
             rho      =  SQRT(1.0_r8+xq2+yq(ipt)*yq(ipt))
             rhoi     =  1.0_r8/rho
             yrh      =  yq(ipt)*rhoi
             F(ipt,1) =  yrh*xq2i
          enddo
          weight_area(iarea) = weight_area(iarea)+sum(gsweights(:)*F(:,1))*0.5_r8*dx(1,iseg,iarea)! integral
       end do
       f2 = f2+weight_area(iarea)*c(iarea)
    end do
    f2 = f2-flux !integral error
    iter=0
    if (abs(f2-f1)<eps) then
      !
      ! in case the first guess is converged
      !
      return
    end if


    dgamma=(gamma2-gamma1)*f2/(f2-f1);
    gamma3 = gamma2-dgamma;                    ! Newton "guess" for gamma
    gamma1 = gamma2; f1 = f2; gamma2 = gamma3; ! prepare for iteration
    do iter=1,iter_max
       !
       ! update vertex location: flow_case dependent to avoid many zero operations
       !
       select case(flow_case)
       case(-4)
          iarea=1
          dx       (:,2,1) =  gamma3*dgam_vec (:,1)
          x        (:,1,1) =  x_start(:,1)+gamma3*dgam_vec(:,1)
          dx       (:,1,1) = -gamma3*dgam_vec (:,1)

       case(-2)
          iarea=1
          dx       (:,1,iarea) =  gamma3*dgam_vec (:,1)
          x        (:,2,iarea) =  x_start(:,2)+gamma3*dgam_vec(:,1)
          dx       (:,2,iarea) = -gamma3*dgam_vec (:,1)
       case(-1)
          !
          ! to compute first-guess perpendicular displacements for iside=1
          !
          iarea=1
          x        (:,1,iarea) = x_start(:,1)+gamma3*dgam_vec(:,1)
          dx       (:,1,iarea) = -dx_static(:,1,iarea)
          x        (:,2,iarea) = x_start(:,2)+gamma3*dgam_vec(:,1)
          dx       (:,2,iarea) = x_start(:,2)-x(:,2,iarea)
       case(0)
          iarea=3
          xtmp = x_start(:,1)+gamma3*dgam_vec(:,1)
          dx       (:,1,iarea) = xtmp(:  )-x(:,1,iarea)           !dynamic - line 2
          x        (:,2,iarea) = xtmp(:  )                        !dynamic - line 3
          dx       (:,2,iarea) = x_static(:,2,iarea)-x(:,2,iarea) !dynamic - line 3
       case(1)
          iarea=2
          xtmp(:        ) = x_start(:,1)+gamma3*dgam_vec(:,1)
          dx  (:,1,iarea) = xtmp(:)-x(:,1,iarea)        !dynamic - line 2
          x   (:,2,iarea) = xtmp(:)                     !dynamic  - line 3
          dx  (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 3

          iarea            = 3
          xtmp (:  )       = x_start(:,4)+gamma3*dgam_vec(:,4)
          xtmp2(:  )       = x_start(:,5)+gamma3*dgam_vec(:,5)
          dx   (:,1,iarea) = xtmp(:)-x(:,1,iarea)       !dynamic
          x    (:,2,iarea) = xtmp (:)         !dynamic
          dx   (:,2,iarea) = xtmp2(:)-xtmp(:) !dynamic
          x    (:,3,iarea) = xtmp2(:)              !dynamic
          dx   (:,3,iarea) = x_start(:,5)-xtmp2(:) !dynamic

          iarea         = 4
          xtmp    (:  ) = x_start(:,6)+gamma3*dgam_vec(:,6)
          dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea)    !dynamic - line 2
          x        (:,2,iarea) = xtmp(:)                     !dynamic  -line 2
          dx       (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 2
       case(2)
          iarea=2
          xtmp(:        ) = x_start(:,1)+gamma3*dgam_vec(:,1)
          dx  (:,1,iarea) = xtmp(:)-x(:,1,iarea)        !dynamic - line 2
          x   (:,2,iarea) = xtmp(:)                     !dynamic  - line 3
          dx  (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 3

          iarea=3
          xtmp(:        ) = x_start(:,4)+gamma3*dgam_vec(:,4)!
          dx  (:,1,iarea) = xtmp(:)-x(:,1,iarea)        !dynamic - line 1
          x   (:,2,iarea) = xtmp(:)                     !dynamic  -line 2
          dx  (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 2
       case(3)
          iarea         = 3
          xtmp    (:  ) = x_start(:,5)+gamma3*dgam_vec(:,5)
          dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea) !dynamic - line 2
          x        (:,2,iarea) = xtmp(:)                     !dynamic  -line 2
          dx       (:,2,iarea) = x_static(:,2,iarea)-xtmp(:) !dynamic - line 2

          iarea         = 4
          xtmp    (:  ) = x_start(:,6)+gamma3*dgam_vec(:,6)
          dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea)    !dynamic - line 2
          x        (:,2,iarea) = xtmp(:)                     !dynamic  -line 2
          dx       (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 2
       case(4)
          iarea           = 1
          xtmp(:        ) = x_start(:,1)+gamma3*dgam_vec(:,1)
          dx  (:,1,iarea) = xtmp(:)-x(:,1,iarea)       !dynamic
          x (:,2,iarea) = xtmp(:)                      !dynamic
          dx(:,2,iarea) = x_static(:,1,iarea)-xtmp(:)  !dynamic

          iarea         = 2
          xtmp    (:  ) = x_start(:,2)+gamma3*dgam_vec(:,2)
          xtmp2   (:  ) = x_start(:,3)+gamma3*dgam_vec(:,3)

          dx  (:,1,iarea) = xtmp(:)-x(:,1,iarea)    !dynamic

          x (:,2,iarea) = xtmp (:)          !dynamic
          dx(:,2,iarea) = xtmp2(:)-xtmp(:)  !dynamic

          x (:,3,iarea) = xtmp2(:)                !dynamic
          dx(:,3,iarea) = x(:,1,iarea)-xtmp2(:)   !dynamic

          iarea            = 3
          xtmp (:        ) = x_start(:,4)+gamma3*dgam_vec(:,4)
          dx   (:,1,iarea) = xtmp(:)-x(:,1,iarea)       !dynamic - line 1
          x    (:,2,iarea) = xtmp(:)                     !dynamic  -line 2
          dx   (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 2
       case(5)
          iarea                = 3
          xtmp    (:  )        = x_start(:,5)+gamma3*dgam_vec(:,5)
          dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea) !dynamic - line 2
          x        (:,2,iarea) = xtmp(:)                     !dynamic  -line 2
          dx       (:,2,iarea) = x_static(:,2,iarea)-xtmp(:) !dynamic - line 2

          iarea         = 4
          xtmp    (:  ) = x_start(:,6)+gamma3*dgam_vec(:,6)
          xtmp2   (:  ) = x_start(:,7)+gamma3*dgam_vec(:,7)

          dx(:,1,iarea) = xtmp(:)-x(:,1,iarea)   !dynamic - line 1
          x (:,2,iarea) = xtmp(:)          !dynamic -line 2
          dx       (:,2,iarea) = xtmp2(:)-xtmp(:) !dynamic - line 2
          x        (:,3,iarea) = xtmp2(:)               !dynamic  -line 1
          dx       (:,3,iarea) = x(:,1,iarea)-xtmp2(:)  !dynamic - line 1

          iarea             = 5
          xtmp  (:  )       = x_start(:,8)+gamma3*dgam_vec(:,8)

          dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea)   !dynamic - line 1
          x        (:,2,iarea) = xtmp(:)                     !dynamic -line 2
          dx       (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 2
       case(6)
          iarea = 1
          xtmp(:  ) = x_start(:,1)+gamma3*dgam_vec(:,1)
          dx  (:,1,iarea) = xtmp(:)-x(:,1,iarea)       !dynamic
          x (:,2,iarea) = xtmp(:)                      !dynamic
          dx(:,2,iarea) = x_static(:,1,iarea)-xtmp(:)  !dynamic

          iarea         = 2
          xtmp    (:  ) = x_start(:,2)+gamma3*dgam_vec(:,2)
          xtmp2   (:  ) = x_start(:,3)+gamma3*dgam_vec(:,3)

          dx(:,1,iarea) = xtmp(:)-x(:,1,iarea)    !dynamic
          x (:,2,iarea) = xtmp (:)          !dynamic
          dx(:,2,iarea) = xtmp2(:)-xtmp(:)  !dynamic
          x (:,3,iarea) = xtmp2(:)                !dynamic
          dx(:,3,iarea) = x(:,1,iarea)-xtmp2(:)   !dynamic

          iarea            = 3
          xtmp (:  )       = x_start(:,4)+gamma3*dgam_vec(:,4)
          xtmp2(:  )       = x_start(:,5)+gamma3*dgam_vec(:,5)
          dx   (:,1,iarea) = xtmp(:)-x(:,1,iarea)       !dynamic
          x    (:,2,iarea) = xtmp (:)         !dynamic
          dx   (:,2,iarea) = xtmp2(:)-xtmp(:) !dynamic
          x    (:,3,iarea) = xtmp2(:)              !dynamic
          dx   (:,3,iarea) = x_start(:,5)-xtmp2(:) !dynamic

          iarea         = 4
          xtmp    (:  ) = x_start(:,6)+gamma3*dgam_vec(:,6)
          dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea)    !dynamic - line 2
          x        (:,2,iarea) = xtmp(:)                     !dynamic  -line 2
          dx       (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 2
       case(7)
          iarea=2
          xtmp(:        ) = x_start(:,1)+gamma3*dgam_vec(:,1)
          dx  (:,1,iarea) = xtmp(:)-x(:,1,iarea)        !dynamic - line 2
          x   (:,2,iarea) = xtmp(:)                     !dynamic  - line 3
          dx  (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 3

          iarea            = 3
          xtmp (:  )       = x_start(:,4)+gamma3*dgam_vec(:,4)
          xtmp2(:  )       = x_start(:,5)+gamma3*dgam_vec(:,5)
          dx   (:,1,iarea) = xtmp(:)-x(:,1,iarea)       !dynamic
          x    (:,2,iarea) = xtmp (:)         !dynamic
          dx   (:,2,iarea) = xtmp2(:)-xtmp(:) !dynamic
          x    (:,3,iarea) = xtmp2(:)              !dynamic
          dx   (:,3,iarea) = x_start(:,5)-xtmp2(:) !dynamic

          iarea      = 4
          xtmp    (:  ) = x_start(:,6)+gamma3*dgam_vec(:,6)
          xtmp2   (:  ) = x_start(:,7)+gamma3*dgam_vec(:,7)

          dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea) !dynamic
          x        (:,2,iarea) = xtmp(:)              !dynamic
          dx       (:,2,iarea) = xtmp2(:)-xtmp(:)     !dynamic
          x        (:,3,iarea) = xtmp2(:)               !dynamic
          dx       (:,3,iarea) = x(:,1,iarea)-xtmp2(:)  !dynamic

          iarea      = 5
          xtmp (:  ) = x_start(:,8)+gamma3*dgam_vec(:,8)
          dx   (:,1,iarea) = xtmp(:)-x(:,1,iarea)   !dynamic - line 1
          x    (:,2,iarea) = xtmp(:)                     !dynamic -line 2
          dx   (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 2
       case(8)
          iarea = 1
          xtmp(:  ) = x_start(:,1)+gamma3*dgam_vec(:,1)
          dx  (:,1,iarea) = xtmp(:)-x(:,1,iarea)       !dynamic
          x (:,2,iarea) = xtmp(:)                      !dynamic
          dx(:,2,iarea) = x_static(:,1,iarea)-xtmp(:)  !dynamic

          iarea         = 2
          xtmp    (:  ) = x_start(:,2)+gamma3*dgam_vec(:,2)
          xtmp2   (:  ) = x_start(:,3)+gamma3*dgam_vec(:,3)

          dx(:,1,iarea) = xtmp(:)-x(:,1,iarea)    !dynamic
          x (:,2,iarea) = xtmp (:)          !dynamic
          dx(:,2,iarea) = xtmp2(:)-xtmp(:)  !dynamic
          x (:,3,iarea) = xtmp2(:)                !dynamic
          dx(:,3,iarea) = x(:,1,iarea)-xtmp2(:)   !dynamic

          iarea            = 3
          xtmp (:  )       = x_start(:,4)+gamma3*dgam_vec(:,4)
          xtmp2(:  )       = x_start(:,5)+gamma3*dgam_vec(:,5)
          dx   (:,1,iarea) = xtmp(:)-x(:,1,iarea)       !dynamic
          x    (:,2,iarea) = xtmp (:)         !dynamic
          dx   (:,2,iarea) = xtmp2(:)-xtmp(:) !dynamic
          x    (:,3,iarea) = xtmp2(:)              !dynamic
          dx   (:,3,iarea) = x_start(:,5)-xtmp2(:) !dynamic

          iarea      = 4
          xtmp    (:  ) = x_start(:,6)+gamma3*dgam_vec(:,6)
          xtmp2   (:  ) = x_start(:,7)+gamma3*dgam_vec(:,7)

          dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea) !dynamic
          x        (:,2,iarea) = xtmp(:)              !dynamic
          dx       (:,2,iarea) = xtmp2(:)-xtmp(:)     !dynamic
          x        (:,3,iarea) = xtmp2(:)               !dynamic
          dx       (:,3,iarea) = x(:,1,iarea)-xtmp2(:)  !dynamic

          iarea      = 5
          xtmp (:  ) = x_start(:,8)+gamma3*dgam_vec(:,8)
          dx   (:,1,iarea) = xtmp(:)-x(:,1,iarea)   !dynamic - line 1
          x    (:,2,iarea) = xtmp(:)                     !dynamic -line 2
          dx   (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 2
       case default
          call endrun('flow case not defined in get_flux_segments_area_iterate')
       end select
       !
       ! compute flux integral
       !
       f2 = 0.0_r8
       weight_area=w_static
       do iarea=1,num_area
         do iseg=1,num_seg(iarea)
!rck vector directive needed here
!DIR$ SIMD
           do ipt=1,ngpc

             xq(ipt) = x(1,iseg,iarea)+dx(1,iseg,iarea)*gspts(ipt)! create quadrature point locations
             yq(ipt) = x(2,iseg,iarea)+dx(2,iseg,iarea)*gspts(ipt)

             xq2      =  xq(ipt)*xq(ipt)
             xq2i     =  1.0_r8/(1.0_r8+xq2)
             rho      =  SQRT(1.0_r8+xq2+yq(ipt)*yq(ipt))
             rhoi     =  1.0_r8/rho
             yrh      =  yq(ipt)*rhoi
             F(ipt,1) =  yrh*xq2i
           end do
           weight_area(iarea) = weight_area(iarea)+sum(gsweights(:)*F(:,1))*0.5_r8*dx(1,iseg,iarea)! integral
         end do
         f2 = f2+weight_area(iarea)*c(iarea)
       end do
       f2 = f2-flux !integral error

       !
       ! uncommented logic leads to noise in PS in FKESSLER at element boundary
       !
       !       if (ABS(f2)<eps.or.ABS((gamma2-gamma1)*f2)<eps.or.lexit_after_one_more_iteration) then
       !
       if (ABS(f2)<eps.or.lexit_after_one_more_iteration) then
         gamma=gamma3
         if (gamma>gamma_max) then
           lexit_after_one_more_iteration=.true.
           gamma=gamma_max
           gamma3=gamma_max
         else
           exit
         end if
       else
          !
          ! Newton increment
          !
         if (abs(f2-f1)<eps) then
           !
           ! if entering here abs(f2)>eps and abs(f1)>eps but abs(f2-f1)<eps
           !
           dgamma=-0.5_r8*(gamma2-gamma1)
           lexit_after_one_more_iteration=.true.
         else
           dgamma=(gamma2-gamma1)*f2/(f2-f1)
         endif
         if (ABS(dgamma)>eps) then
           gamma3 = gamma2-dgamma;
         else
           !
           ! dgamma set to minimum displacement to avoid f2-f1=0
           !
           gamma3=gamma2-SIGN(1.0_r8,dgamma)*eps
         end if
         gamma3=MAX(gamma3,gamma_min)
         !
         ! prepare for next iteration
         !
         gamma1 = gamma2; f1 = f2; gamma2 = gamma3;
       endif
     end do
     if (iter>iter_max) write(iulog,*) "WARNING: iteration not converged",&
          ABS(f2),flux,gamma1,gamma2,gamma3,ilev
  end subroutine get_flux_segments_area_iterate

  subroutine define_swept_areas(fvm,ilev,displ,base_vec,base_vtx,idx)
    use control_mod, only : neast, nwest, seast, swest
    implicit none
    type (fvm_struct), intent(inout) :: fvm
    integer          , intent(in)    :: ilev


    integer, parameter :: num_area=5, num_sides=4, imin= 0, imax=nc+1
    real (kind=r8)    , dimension(0:7       , imin:imax,imin:imax,num_sides), intent(out) :: displ
    integer (kind=r8) , dimension(1:2,11    , imin:imax,imin:imax,num_sides), intent(out) :: base_vec
    real (kind=r8)    , dimension(1:2, 6    , imin:imax,imin:imax,num_sides), intent(out) :: base_vtx
    integer           , dimension(2,num_area, imin:imax,imin:imax,num_sides), intent(out) :: idx

    real (kind=r8)        :: flux_sum     (0:nc+1,0:nc+1,2)
    integer               :: degenerate   (1:nc+1,1:nc+1  )
    integer               :: circular_flow(1:nc+1,1:nc+1  )
    integer               :: illcond      (1:nc+1,1:nc+1)
    integer               :: ib,i,j,sgn, iside, iarea

    !
    ! set where reconstruction function is as a function of area and side
    !
    integer, dimension(num_area*4), parameter :: idx_shift_tmp = (/-1,-1, 0, 1, 1,&  !iside=1
                                                                    1, 0, 0, 0, 1,&  !iside=2
                                                                    1, 1, 0,-1,-1,&  !iside=3
                                                                   -1, 0, 0, 0,-1/)  !iside=4

    integer, dimension(num_area*4), parameter :: idy_shift_tmp = (/-1, 0, 0, 0,-1,&  !iside=1
                                                                   -1,-1, 0, 1, 1,&  !iside=2
                                                                    1, 0, 0, 0, 1,&  !iside=3
                                                                    1, 1, 0,-1,-1/)  !iside=4

    integer, dimension(num_area,4), parameter :: idx_shift = RESHAPE(idx_shift_tmp,(/num_area,4/))
    integer, dimension(num_area,4), parameter :: idy_shift = RESHAPE(idy_shift_tmp,(/num_area,4/))

    integer, dimension(4), parameter :: iside_m1 = (/4,1,2,3/)
    integer, dimension(4), parameter :: iside_p1 = (/2,3,4,1/)
    integer, dimension(4), parameter :: iside_p2 = (/3,4,1,2/)
    integer, dimension(4), parameter :: iside_p3 = (/4,1,2,3/)




    integer :: iur,jur,ilr,jlr,iul,jul,ill,jll

    ib = fvm%cubeboundary
    flux_sum(0:nc+1,1:nc+1,1) = fvm%se_flux(0:nc+1,0:nc  ,3,ilev)-fvm%se_flux(0:nc+1,1:nc+1,1,ilev)
    flux_sum(1:nc+1,0:nc+1,2) = fvm%se_flux(0:nc  ,0:nc+1,2,ilev)-fvm%se_flux(1:nc+1,0:nc+1,4,ilev)

    !
    ! Degenerate case ("two departure points")
    !
    !           ||  |                        || no change in this situation ||  no change in this situation
    !           ||  |                        ||                             ||
    !           ||--------                   ||----------                   ||----------
    !           ||  |                        ||                             ||
    ! =======================      =======================         =====================
    !       |   ||                       |   ||                             ||
    !  -----|---||                 ------|---||                    ---------||
    !       |   ||                       |   ||                             ||
    !       |   ||                       |   ||                             ||
    !
    !
    where (flux_sum(0:nc,1:nc+1,1)*flux_sum(1:nc+1,1:nc+1,1)<0.0_r8.and.flux_sum(1:nc+1,0:nc,2)*flux_sum(1:nc+1,1:nc+1,2)<0.0_r8)
       degenerate(:,:) = 0
    elsewhere
       degenerate(:,:) = 1
    end where

    if (ib>0) then
       if (ib==swest) degenerate(1   ,1   ) = 1
       if (ib==nwest) degenerate(1   ,nc+1) = 1
       if (ib==neast) degenerate(nc+1,nc+1) = 1
       if (ib==seast) degenerate(nc+1,1   ) = 1
    end if

    !
    ! preset =1 and only ever clear to 0 below: the sgn loop runs sgn=-1 then
    ! sgn=+1, so an else-branch reset on the sgn=+1 pass would wipe a
    ! circular-flow detection made at sgn=-1.  Detection for either sign sticks.
    !
    circular_flow = 1
    do j=1,nc+1
       do i=1,nc+1
          do sgn=-1,1,2
             if (&
                  sgn*flux_sum(i-1,j,1)<0.0_r8.and.sgn*flux_sum(i,j-1,2)>0.0_r8.and.&
                  sgn*flux_sum(i  ,j,1)>0.0_r8.and.sgn*flux_sum(i,j  ,2)<0.0_r8) then
                circular_flow(i,j) = 0
             end if
          end do
       end do
    end do
    !
    ! wrap around corners
    !
    if (ib==nwest) then
       flux_sum(0,nc+1,1) = fvm%se_flux(0,nc,3,ilev)-fvm%se_flux(1,nc+1,4,ilev)
       flux_sum(1,nc+1,2) = fvm%se_flux(0,nc,3,ilev)-fvm%se_flux(1,nc+1,4,ilev)

       i=1;j=nc+1;
       circular_flow(i,j) = 1
       do sgn=-1,1,2
          if (&
               sgn*flux_sum(i,j-1,2)>0.0_r8.and.&
               sgn*flux_sum(i  ,j,1)>0.0_r8.and.sgn*flux_sum(i,j  ,2)<0.0_r8) then
             circular_flow(i,j) = 0
          end if
       end do
    else if (ib==swest) then
       flux_sum(0,1,1) = fvm%se_flux(1,0,4,ilev)-fvm%se_flux(0,1,1,ilev)
       flux_sum(1,0,2) = fvm%se_flux(0,1,1,ilev)-fvm%se_flux(1,0,4,ilev)
       i=1;j=1;
       circular_flow(i,j) = 1
       do sgn=-1,1,2
          if (&
               sgn*flux_sum(i-1,j,1)<0.0_r8.and.&
               sgn*flux_sum(i  ,j,1)>0.0_r8.and.sgn*flux_sum(i,j  ,2)<0.0_r8) then
             circular_flow(i,j) = 0
          end if
       end do
    else if (ib==neast) then
       flux_sum(nc+1,nc+1,1) = fvm%se_flux(nc+1,nc,3,ilev)-fvm%se_flux(nc,nc+1,2,ilev)
       flux_sum(nc+1,nc+1,2) = fvm%se_flux(nc,nc+1,2,ilev)-fvm%se_flux(nc+1,nc,3,ilev)
       i=nc+1;j=nc+1;
       circular_flow(i,j) = 1
       do sgn=-1,1,2
          if (&
               sgn*flux_sum(i-1,j,1)<0.0_r8.and.sgn*flux_sum(i,j-1,2)>0.0_r8.and.&
               sgn*flux_sum(i,j  ,2)<0.0_r8) then
             circular_flow(i,j) = 0
          end if
       end do
    else if (ib==seast) then
       flux_sum(nc+1,1   ,1) = fvm%se_flux(nc,0,2,ilev)-fvm%se_flux(nc+1,1,1,ilev)
       flux_sum(nc+1,0   ,2) = fvm%se_flux(nc,0,2,ilev)-fvm%se_flux(nc+1,1,1,ilev)
       i=nc+1;j=1;
       circular_flow(i,j) = 1
       do sgn=-1,1,2
          if (&
               sgn*flux_sum(i-1,j,1)<0.0_r8.and.sgn*flux_sum(i,j-1,2)>0.0_r8.and.&
               sgn*flux_sum(i,j  ,2)<0.0_r8) then
             circular_flow(i,j) = 0
          end if
       end do
    end if
    illcond = circular_flow*degenerate
    !
    !
    !
    !
    do iside=1,4
       do j=jmin_side(iside),jmax_side(iside)
          do i=imin_side(iside),imax_side(iside)
             if (fvm%se_flux(i,j,iside,ilev)>eps) then
                iur = i+idx_shift(4,iside); jur = j+idy_shift(4,iside) !(i,j) index of upper right quadrant
                ilr = i+idx_shift(5,iside); jlr = j+idy_shift(5,iside) !(i,j) index of lower left  quadrant
                iul = i+idx_shift(2,iside); jul = j+idy_shift(2,iside) !(i,j) index of upper right quadrant
                ill = i+idx_shift(1,iside); jll = j+idy_shift(1,iside) !(i,j) index of lower left  quadrant

                !iside=1
                if (iside==1) then
                displ(0,i,j,iside) = -flux_sum   (i  ,j  ,1)*illcond(i,j)     !center left
                displ(1,i,j,iside) = -flux_sum   (i  ,j  ,1)*illcond(i+1,j)   !center right
                displ(2,i,j,iside) =  flux_sum   (i+1,j  ,2)*illcond(i+1,j)   !c2
                displ(3,i,j,iside) = -flux_sum   (i  ,j  ,2)*illcond(i  ,j)   !c3
                displ(4,i,j,iside) = -flux_sum   (i+1,j  ,1)*illcond(i+1,j)   !r1
                displ(5,i,j,iside) = -flux_sum   (i+1,j-1,2)*illcond(i+1,j)   !r2
                displ(6,i,j,iside) = -flux_sum   (i-1,j  ,1)*illcond(i  ,j)   !l1
                displ(7,i,j,iside) =  flux_sum   (i  ,j-1,2)*illcond(i  ,j)   !l2

                end if
                if (iside==2) then
                !iside=2
                displ(0,i,j,iside) =  flux_sum   (i+1,j  ,2)*illcond(i+1,j  )     !center left
                displ(1,i,j,iside) =  flux_sum   (i+1,j  ,2)*illcond(i+1,j+1)   !center right
                displ(2,i,j,iside) =  flux_sum   (i  ,j+1,1)*illcond(i+1,j+1)   !c2
                displ(3,i,j,iside) = -flux_sum   (i  ,j  ,1)*illcond(i+1,j  )   !c3
                displ(4,i,j,iside) =  flux_sum   (i+1,j+1,2)*illcond(i+1,j+1)   !r1
                displ(5,i,j,iside) = -flux_sum   (i+1,j+1,1)*illcond(i+1,j+1)   !r2
                displ(6,i,j,iside) =  flux_sum   (i+1,j-1,2)*illcond(i+1,j)   !l1
                displ(7,i,j,iside) =  flux_sum   (i+1,j  ,1)*illcond(i+1,j)   !l2
                end if
                !iside=3
                if (iside==3) then
                displ(0,i,j,iside) =  flux_sum   (i  ,j+1,1)*illcond(i+1,j+1)     !center left
                displ(1,i,j,iside) =  flux_sum   (i  ,j+1,1)*illcond(i  ,j+1)   !center right
                displ(2,i,j,iside) = -flux_sum   (i  ,j  ,2)*illcond(i  ,j+1)   !c2
                displ(3,i,j,iside) =  flux_sum   (i+1,j  ,2)*illcond(i+1,j+1)   !c3
                displ(4,i,j,iside) =  flux_sum   (i-1,j+1,1)*illcond(i  ,j+1)   !r1
                displ(5,i,j,iside) =  flux_sum   (i  ,j+1,2)*illcond(i  ,j+1)   !r2
                displ(6,i,j,iside) =  flux_sum   (i+1,j+1,1)*illcond(i+1,j+1)   !l1
                displ(7,i,j,iside) = -flux_sum   (i+1,j+1,2)*illcond(i+1,j+1)   !l2
                end if
                if (iside==4) then
                !iside=4
                displ(0,i,j,iside) = -flux_sum   (i  ,j  ,2)*illcond(i  ,j+1)     !center left
                displ(1,i,j,iside) = -flux_sum   (i  ,j  ,2)*illcond(i  ,j  )   !center right
                displ(2,i,j,iside) = -flux_sum   (i  ,j  ,1)*illcond(i  ,j  )   !c2
                displ(3,i,j,iside) =  flux_sum   (i  ,j+1,1)*illcond(i  ,j+1)   !c3
                displ(4,i,j,iside) = -flux_sum   (i  ,j-1,2)*illcond(i  ,j  )   !r1
                displ(5,i,j,iside) =  flux_sum   (i-1,j  ,1)*illcond(i  ,j  )   !r2
                displ(6,i,j,iside) = -flux_sum   (i  ,j+1,2)*illcond(i  ,j+1)   !l1
                displ(7,i,j,iside) = -flux_sum   (i-1,j+1,1)*illcond(i  ,j+1)   !l2
                end if

                base_vtx(:,1,i,j,iside) = fvm%vtx_cart(iside,:,i  ,j            )       !vertex center left
                base_vtx(:,2,i,j,iside) = fvm%vtx_cart(iside_p1(iside),:,i  ,j  )       !vertex center right
                base_vtx(:,3,i,j,iside) = fvm%vtx_cart(iside,:,iur,jur          )       !vertex upper right
                base_vtx(:,4,i,j,iside) = fvm%vtx_cart(iside_p3(iside),:,ilr,jlr)       !vertex lower right
                base_vtx(:,5,i,j,iside) = fvm%vtx_cart(iside_p1(iside),:,iul,jul)       !vertex upper left
                base_vtx(:,6,i,j,iside) = fvm%vtx_cart(iside_p2(iside),:,ill,jll)       !vertex lower left

                base_vec(:, 1,i,j,iside) = fvm%flux_vec    (:,i  ,j  ,iside          )      !vector center
                base_vec(:, 2,i,j,iside) = fvm%flux_vec    (:,i  ,j  ,iside_p1(iside))      !vector center right
                base_vec(:, 3,i,j,iside) = fvm%flux_vec    (:,i  ,j  ,iside_p3(iside))      !vector center left
                base_vec(:, 4,i,j,iside) = fvm%flux_vec    (:,iur,jur,iside          )      !vector upper right 1
                base_vec(:, 5,i,j,iside) = fvm%flux_vec    (:,iur,jur,iside_p3(iside))      !vector upper right 2
                base_vec(:, 6,i,j,iside) = fvm%flux_vec    (:,ilr,jlr,iside_p3(iside))      !vector lower right 1
                base_vec(:, 7,i,j,iside) = fvm%flux_vec    (:,ilr,jlr,iside_p2(iside))      !vector lower right 2
                base_vec(:, 8,i,j,iside) = fvm%flux_vec    (:,iul,jul,iside          )      !vector upper left 1
                base_vec(:, 9,i,j,iside) = fvm%flux_vec    (:,iul,jul,iside_p1(iside))      !vector upper left 2
                base_vec(:,10,i,j,iside) = fvm%flux_vec    (:,ill,jll,iside_p1(iside))      !vector lower left 1
                base_vec(:,11,i,j,iside) = fvm%flux_vec    (:,ill,jll,iside_p2(iside))      !vector lower left 2

                do iarea=1,5
                   idx(1,iarea,i,j,iside) = i+idx_shift(iarea,iside)
                   idx(2,iarea,i,j,iside) = j+idy_shift(iarea,iside)
                end do
             else
                displ(:,i,j,iside) = 9D99!for debugging
             end if
          end do
       end do
    end do
    !
    ! wrap around corners here
    !

  end subroutine define_swept_areas


  !
  ! Notation conventions used in define_area subroutines
  !
  !
  !
  !   ^    ||--->   ^   <---||    ^
  !  /|\   || 3    /|\    2 ||   /|\
  !   | 6  ||     1 |       ||    | 4
  !   |    ||       |       ||    |
  ! =================================
  !        ||               ||
  !        ||               ||
  !      7 ||               || 5
  !    <---||               ||--->
  !

  subroutine define_area1_area2(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg, num_seg_static,&
       x_start, dgam_vec)
    implicit none
    integer, intent(in) :: i,j,iside
    integer, parameter :: num_area=5, num_sides=4, imin= 0, imax=nc+1
    real (kind=r8)    , dimension(0:7       , imin:imax,imin:imax,num_sides), intent(inout) :: displ
    integer (kind=r8) , dimension(1:2,11    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vec
    real (kind=r8)    , dimension(1:2, 6    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vtx
    integer, parameter :: num_seg_max=5
    REAL(KIND=r8), dimension(2,num_seg_max,num_area), intent(inout) :: x, dx, x_static, dx_static
    integer             , dimension(num_area)              , intent(inout) :: num_seg, num_seg_static
    REAL(KIND=r8), dimension(2,8)                   , intent(inout):: x_start, dgam_vec


    real (kind=r8)    , dimension(2,3) :: xdep !departure points
    real (kind=r8)                     :: gamma
    integer :: iarea


    REAL(KIND=r8) :: xtmp(2),xtmp2(2)
    !
    !
    !        ||-----        ||
    !       /||             ||
    !      / ||             ||
    !  ===X=========================
    !     | /||             ||
    !     |/ ||             ||
    !     *  ||             ||
    !
    !
    ! crossing X
    if (SUM(ABS(base_vec(:,9,i,j,iside))).NE.0) then
       gamma = displ(0,i,j,iside)*displ(7,i,j,iside)/(displ(0,i,j,iside)-displ(6,i,j,iside))
!       gamma = MAX(MIN(gamma,displ(7,i,j,iside),-displ(3,i,j,iside)),0.0_r8)!MWR manuscript
       gamma = MAX(MIN(gamma,displ(7,i,j,iside),-0.25_r8*displ(3,i,j,iside)),0.0_r8)
    else
       !
       ! corner case
       !
       gamma=displ(0,i,j,iside)
    end if


    xdep    (:,1) = base_vtx(:, 6,i,j,iside)+displ(7,i,j,iside)*base_vec(:,10,i,j,iside)-displ(6,i,j,iside)*base_vec(:,11,i,j,iside)
    x_start (:,1) = base_vtx(:, 6,i,j,iside)
    dgam_vec(:,1) = base_vec(:,10,i,j,iside)*gamma

    xdep(:,2) = base_vtx(:,2,i,j,iside)+displ(1,i,j,iside)*base_vec(:, 1,i,j,iside)+displ(2,i,j,iside)*base_vec(:, 2,i,j,iside)

    iarea                  = 1
    num_seg       (iarea)  = 2
    num_seg_static(iarea)  = 1

    x_static (:,1,iarea) = base_vtx(:,6,i,j,iside)       !static
    dx_static(:,1,iarea) = xdep(:,1)-x_static(:,1,iarea) !static

    xtmp(:        ) = x_start(:,1)+dgam_vec(:,1)
    x   (:,1,iarea) = xdep(:,1)                  !static
    dx  (:,1,iarea) = xtmp(:)-x(:,1,iarea)       !dynamic

    x (:,2,iarea) = xtmp(:)                      !dynamic
    dx(:,2,iarea) = x_static(:,1,iarea)-xtmp(:)  !dynamic
    !
    !
    !
    iarea                  = 2
    num_seg       (iarea)  = 3

    x_start (:,2) = base_vtx(:,5,i,j,iside)
    dgam_vec(:,2) = base_vec(:,9,i,j,iside)*gamma
    xtmp    (:  ) = x_start(:,2)+dgam_vec(:,2)

    x_start (:,3) = base_vtx(:,5,i,j,iside)
    dgam_vec(:,3) = base_vec(:,8,i,j,iside)*displ(0,i,j,iside)
    xtmp2   (:  ) = x_start(:,3)+dgam_vec(:,3)

    x   (:,1,iarea) = base_vtx(:,5,i,j,iside) !static
    dx  (:,1,iarea) = xtmp(:)-x(:,1,iarea)    !dynamic

    x (:,2,iarea) = xtmp (:)          !dynamic
    dx(:,2,iarea) = xtmp2(:)-xtmp(:)  !dynamic

    x (:,3,iarea) = xtmp2(:)                !dynamic
    dx(:,3,iarea) = x(:,1,iarea)-xtmp2(:)   !dynamic
  end subroutine define_area1_area2


  subroutine define_area2(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg, num_seg_static,x_start, dgam_vec,&
       displ_first_guess)
    implicit none
    integer, intent(in) :: i,j,iside
    integer, parameter :: num_area=5, num_sides=4, imin= 0, imax=nc+1
    real (kind=r8)    , dimension(0:7       , imin:imax,imin:imax,num_sides), intent(inout) :: displ
    integer (kind=r8) , dimension(1:2,11    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vec
    real (kind=r8)    , dimension(1:2, 6    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vtx
    integer, parameter :: num_seg_max=5
    REAL(KIND=r8), dimension(2,num_seg_max,num_area), intent(inout) :: x, dx, x_static, dx_static
    integer             , dimension(num_area)              , intent(inout) :: num_seg, num_seg_static
    REAL(KIND=r8), dimension(2,8)                   , intent(inout):: x_start, dgam_vec


    real (kind=r8)    , dimension(2,3) :: xdep !departure points
    real (kind=r8), optional, intent(out)        :: displ_first_guess
    real (kind=r8) :: gamma
    integer :: iarea


    REAL(KIND=r8) :: xtmp(2)
    ! *: xdep(:,1)
    ! x: xtmp
    !
    !      2 ||             ||
    !     *--x              ||
    !     1\3||1            ||
    !       \||             ||
    !  =============================
    !        ||             ||
    !
    !
    ! compute departure points (xdep(1) is left; xdep(3) is right and xdep(2) is midway
    !
    xdep(:,1) = base_vtx(:,5,i,j,iside)+&
         MAX(0.0_r8,displ(6,i,j,iside))*base_vec(:,8,i,j,iside)-displ(3,i,j,iside)*base_vec(:,9,i,j,iside)
    x_start (:,1) = base_vtx(:,5,i,j,iside)
    gamma         = displ(0,i,j,iside)
    dgam_vec(:,1) = base_vec(:,8,i,j,iside)*gamma
    if (present(displ_first_guess)) displ_first_guess = gamma

    iarea                  = 2
    num_seg       (iarea)  = 2
    num_seg_static(iarea)  = 1

    x_static (:,1,iarea) = base_vtx(:,5,i,j,iside)       !static  - line 1
    dx_static(:,1,iarea) = xdep(:,1)-x_static(:,1,iarea) !static  - line 1

    xtmp     (:        ) = x_start(:,1)+dgam_vec(:,1)
    x        (:,1,iarea) = xdep(:,1)                  !static  - line 2
    dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea)       !dynamic - line 2

    x        (:,2,iarea) = xtmp(:)                     !dynamic  - line 3
    dx       (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 3
  end subroutine define_area2


  subroutine define_area3_left(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, &
       num_seg, num_seg_static,x_start, dgam_vec,displ_first_guess)
    implicit none
    integer, intent(in) :: i,j,iside
    integer, parameter :: num_area=5, num_sides=4, imin= 0, imax=nc+1
    real (kind=r8)    , dimension(0:7       , imin:imax,imin:imax,num_sides), intent(inout) :: displ
    integer (kind=r8) , dimension(1:2,11    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vec
    real (kind=r8)    , dimension(1:2, 6    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vtx
    integer, parameter :: num_seg_max=5
    REAL(KIND=r8), dimension(2,num_seg_max,num_area), intent(inout) :: x, dx, x_static, dx_static
    integer             , dimension(num_area)              , intent(inout) :: num_seg, num_seg_static
    REAL(KIND=r8), dimension(2,8)                   , intent(inout):: x_start, dgam_vec
    real (kind=r8), optional, intent(out)        :: displ_first_guess

    real (kind=r8)    , dimension(2,3) :: xdep !departure points
    real (kind=r8)                     :: gamma
    integer :: iarea


    REAL(KIND=r8) :: xtmp(2)

    ! iarea = 3
    !-------------------------------------------------------------------------------------------
    !
    !          xtmp         xdep(2)
    !           |x-----2------*   ||
    !           ||             \  ||
    !           |1              3 ||
    !           ||               \||
    !        ===========4==============
    !
    !
    xdep(:,2) = base_vtx(:,2,i,j,iside)+displ(1,i,j,iside)*base_vec(:,1,i,j,iside)&
         +MAX(0.0_r8,displ(2,i,j,iside))*base_vec(:,2,i,j,iside)
    x_start (:,4) = base_vtx(:,1,i,j,iside)
    gamma         = displ(0,i,j,iside)
    dgam_vec(:,4) = base_vec(:,1,i,j,iside)*gamma
    xtmp    (:  ) = x_start(:,4)+dgam_vec(:,4)

    if (present(displ_first_guess)) displ_first_guess = gamma

    iarea                  = 3
    num_seg       (iarea)  = 2
    num_seg_static(iarea)  = 2

    x_static (:,1,iarea) = xdep(:,2)                         !static  - line 3
    dx_static(:,1,iarea) = base_vtx(:,2,i,j,iside)-xdep(:,2) !static  - line 3

    x_static (:,2,iarea) = base_vtx(:,2,i,j,iside)                         !static  - line 4
    dx_static(:,2,iarea) = base_vtx(:,1,i,j,iside)-base_vtx(:,2,i,j,iside) !static  - line 4

    x        (:,1,iarea) = base_vtx(:,1,i,j,iside)    !static  - line 1
    dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea)       !dynamic - line 1

    x        (:,2,iarea) = xtmp(:)                     !dynamic  -line 2
    dx       (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 2
  end subroutine define_area3_left

  subroutine define_area3_right(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg, &
       num_seg_static,x_start, dgam_vec)
    implicit none
    integer, intent(in) :: i,j,iside
    integer, parameter :: num_area=5, num_sides=4, imin= 0, imax=nc+1
    real (kind=r8)    , dimension(0:7       , imin:imax,imin:imax,num_sides), intent(inout) :: displ
    integer (kind=r8) , dimension(1:2,11    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vec
    real (kind=r8)    , dimension(1:2, 6    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vtx
    integer, parameter :: num_seg_max=5
    REAL(KIND=r8), dimension(2,num_seg_max,num_area), intent(inout) :: x, dx, x_static, dx_static
    integer             , dimension(num_area)              , intent(inout) :: num_seg, num_seg_static
    REAL(KIND=r8), dimension(2,8)                   , intent(inout):: x_start, dgam_vec


    real (kind=r8)    , dimension(2,3) :: xdep !departure points
    real (kind=r8)                     :: gamma
    integer :: iarea

    REAL(KIND=r8) :: xtmp(2)
    !
    !
    !        ||  *-----2----||\
    !        || /1         3|| \
    !        ||/      4     ||
    !  =============================
    !        ||             ||
    !        ||             ||
    !        ||             ||
    !
    xdep(:,1) = base_vtx(:,1,i,j,iside)+displ(0,i,j,iside)*base_vec(:,1,i,j,iside)&
         +MAX(0.0_r8,displ(3,i,j,iside))*base_vec(:,3,i,j,iside)
    x_start (:,5) = base_vtx(:,2,i,j,iside)
    gamma         = displ(1,i,j,iside)
    dgam_vec(:,5) = base_vec(:,1,i,j,iside)*gamma
    xtmp    (:  ) = x_start(:,5)+dgam_vec(:,5)

    iarea                  = 3
    num_seg       (iarea)  = 2
    num_seg_static(iarea)  = 2

    x_static (:,1,iarea) = base_vtx(:,1,i,j,iside)           !static  - line 1
    dx_static(:,1,iarea) = xdep(:,1)-base_vtx(:,1,i,j,iside) !static  - line 1

    x_static (:,2,iarea) = base_vtx(:,2,i,j,iside)                         !static  - line 4
    dx_static(:,2,iarea) = base_vtx(:,1,i,j,iside)-base_vtx(:,2,i,j,iside) !static  - line 4

    x        (:,1,iarea) = xdep(:,1)            !static  - line 2
    dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea) !dynamic - line 2

    x        (:,2,iarea) = xtmp(:)                     !dynamic  -line 2
    dx       (:,2,iarea) = x_static(:,2,iarea)-xtmp(:) !dynamic - line 2
  end subroutine define_area3_right


  subroutine define_area3_left_right(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg, &
       num_seg_static,x_start, dgam_vec)
    implicit none
    integer, parameter  :: num_area=5, num_sides=4, imin= 0, imax=nc+1
    integer, parameter  :: num_seg_max=5
    integer,                                                                 intent(in)   :: i,j,iside
    real (kind=r8),    dimension(0:7       , imin:imax,imin:imax,num_sides), intent(inout):: displ
    integer (kind=r8), dimension(1:2,11    , imin:imax,imin:imax,num_sides), intent(inout):: base_vec
    real (kind=r8),    dimension(1:2, 6    , imin:imax,imin:imax,num_sides), intent(inout):: base_vtx
    real(KIND=r8),     dimension(2,num_seg_max,num_area),                    intent(inout):: x, dx, x_static, dx_static
    integer,           dimension(num_area),                                  intent(inout):: num_seg, num_seg_static
    real(KIND=r8),     dimension(2,8),                                       intent(inout):: x_start, dgam_vec

    real (kind=r8)      :: gamma
    integer             :: iarea
    real(KIND=r8)       :: xtmp(2),xtmp2(2)
    !
    !        ||-------------||
    !       /||             ||\
    !        ||             ||
    !  =============================
    !        ||             ||
    !        ||             ||
    !        ||             ||
    !
    x_start (:,4) = base_vtx(:,1,i,j,iside)
    x_start (:,5) = base_vtx(:,2,i,j,iside)
    gamma         = displ(0,i,j,iside)
    dgam_vec(:,4) = base_vec(:,1,i,j,iside)*gamma
    dgam_vec(:,5) = base_vec(:,1,i,j,iside)*gamma
    xtmp    (:  ) = x_start(:,4)+dgam_vec(:,4)
    xtmp2   (:  ) = x_start(:,5)+dgam_vec(:,5)

    iarea                  = 3
    num_seg       (iarea)  = 3
    num_seg_static(iarea)  = 1

    x_static (:,1,iarea) = base_vtx(:,2,i,j,iside)                         !static
    dx_static(:,1,iarea) = base_vtx(:,1,i,j,iside)-base_vtx(:,2,i,j,iside) !static

    x        (:,1,iarea) = base_vtx(:,1,i,j,iside)    !static
    dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea)       !dynamic

    x        (:,2,iarea) = xtmp (:)         !dynamic
    dx       (:,2,iarea) = xtmp2(:)-xtmp(:) !dynamic

    x        (:,3,iarea) = xtmp2(:)              !dynamic
    dx       (:,3,iarea) = x_start(:,5)-xtmp2(:) !dynamic
  end subroutine define_area3_left_right

  subroutine define_area4_area5(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg, &
       num_seg_static,x_start, dgam_vec,displ_first_guess)
    implicit none
    integer, intent(in) :: i,j,iside
    integer, parameter :: num_area=5, num_sides=4, imin= 0, imax=nc+1
    integer, parameter :: num_seg_max=5
    real (kind=r8),    dimension(0:7       , imin:imax,imin:imax,num_sides), intent(inout) :: displ
    integer (kind=r8), dimension(1:2,11    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vec
    real (kind=r8),    dimension(1:2, 6    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vtx
    real(KIND=r8),     dimension(2,num_seg_max,num_area), intent(inout) :: x, dx, x_static, dx_static
    integer,           dimension(num_area),               intent(inout) :: num_seg, num_seg_static
    real(KIND=r8),     dimension(2,8),                    intent(inout) :: x_start, dgam_vec
    real(KIND=r8),     optional,                          intent(out)   :: displ_first_guess


    real (kind=r8)    , dimension(2,3) :: xdep !departure points
    real (kind=r8)                     :: gamma
    integer :: iarea

    real(KIND=r8) :: xtmp(2),xtmp2(2)
    !
    !        ||     --------||
    !        ||             ||\
    !        ||             || \
    !  =============================
    !        ||             ||\ |
    !        ||             || \|
    !        ||             ||  *
    !
    !
    ! iarea  = 4
    !
    iarea                  = 4
    num_seg       (iarea)  = 3

    if (SUM(ABS(base_vec(:,5,i,j,iside))).NE.0) then
       gamma = displ(1,i,j,iside)*displ(5,i,j,iside)/(displ(1,i,j,iside)-displ(4,i,j,iside))
!       gamma = MAX(MIN(gamma,displ(5,i,j,iside),-displ(2,i,j,iside)),0.0_r8)!MWR manuscript
       gamma = MAX(MIN(gamma,displ(5,i,j,iside),-0.25_r8*displ(2,i,j,iside)),0.0_r8)
    else
       !
       ! corner case
       !
       gamma = displ(1,i,j,iside)
    end if

    if (present(displ_first_guess)) displ_first_guess = displ(1,i,j,iside)

    x_start (:,6) = base_vtx(:,3,i,j,iside)
    dgam_vec(:,6) = base_vec(:,4,i,j,iside)*displ(1,i,j,iside)
    xtmp    (:  ) = x_start(:,6)+dgam_vec(:,6)
    x_start (:,7) = base_vtx(:,3,i,j,iside)
    dgam_vec(:,7) = base_vec(:,5,i,j,iside)*gamma
    xtmp2   (:  ) = x_start(:,7)+dgam_vec(:,7)

    x        (:,1,iarea) = base_vtx(:,3,i,j,iside)!static   -line 1
    dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea)   !dynamic - line 1

    x        (:,2,iarea) = xtmp(:)          !dynamic -line 2
    dx       (:,2,iarea) = xtmp2(:)-xtmp(:) !dynamic - line 2

    x        (:,3,iarea) = xtmp2(:)               !static   -line 1
    dx       (:,3,iarea) = x(:,1,iarea)-xtmp2(:)  !dynamic - line 1
    !
    !iarea = 5
    !
    xdep(:,1) = base_vtx(:,4,i,j,iside)+displ(5,i,j,iside)*base_vec(:,6,i,j,iside)&
         -displ(4,i,j,iside)*base_vec(:,7,i,j,iside)
    x_start (:,8) = base_vtx(:,4,i,j,iside)
    dgam_vec(:,8) = base_vec(:,6,i,j,iside)*gamma
    xtmp    (:  ) = x_start(:,8)+dgam_vec(:,8)

    iarea                  = 5
    num_seg       (iarea)  = 2
    num_seg_static(iarea)  = 1

    x        (:,1,iarea) = base_vtx(:,4,i,j,iside)!static   -line 1
    dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea)   !dynamic - line 1

    x_static (:,1,iarea) = xdep(:,1)                        !static - line 1
    dx_static(:,1,iarea) = x(:,1,iarea)-x_static(:,1,iarea) !static - line 1

    x        (:,2,iarea) = xtmp(:)                     !dynamic -line 2
    dx       (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 2
  end subroutine define_area4_area5


  subroutine define_area4(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg, &
       num_seg_static,x_start, dgam_vec,displ_first_guess)
    implicit none
    integer, parameter :: num_area=5, num_sides=4, imin= 0, imax=nc+1
    integer, parameter :: num_seg_max=5
    integer,                                                                 intent(in)    :: i,j,iside
    real (kind=r8),    dimension(0:7       , imin:imax,imin:imax,num_sides), intent(inout) :: displ
    integer (kind=r8), dimension(1:2,11    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vec
    real (kind=r8),    dimension(1:2, 6    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vtx

    real(KIND=r8),     dimension(2,num_seg_max,num_area), intent(inout) :: x, dx, x_static, dx_static
    integer,           dimension(num_area)              , intent(inout) :: num_seg, num_seg_static
    real(KIND=r8),     dimension(2,8)                   , intent(inout) :: x_start, dgam_vec
    real(KIND=r8), optional,                              intent(out)   :: displ_first_guess



    real (kind=r8), dimension(2,3) :: xdep !departure points
    real (kind=r8)                 :: gamma
    integer                        :: iarea
    real(KIND=r8)                  :: xtmp(2)

    iarea                  = 4
    num_seg       (iarea)  = 2
    num_seg_static(iarea)  = 1

    xdep(:,1) = base_vtx(:,3,i,j,iside)+MAX(0.0_r8,displ(4,i,j,iside))*base_vec(:,4,i,j,iside)&
         -displ(2,i,j,iside)*base_vec(:,5,i,j,iside)
    x_start (:,6) = base_vtx(:,3,i,j,iside)
    gamma         = displ(1,i,j,iside)
    dgam_vec(:,6) = base_vec(:,4,i,j,iside)*gamma
    xtmp    (:  ) = x_start(:,6)+dgam_vec(:,6)

    if (present(displ_first_guess)) displ_first_guess = gamma

    x_static (:,1,iarea) = xdep(:,1)                         !static
    dx_static(:,1,iarea) = base_vtx(:,3,i,j,iside)-xdep(:,1) !static

    x        (:,1,iarea) = base_vtx(:,3,i,j,iside) !static  - line 2
    dx       (:,1,iarea) = xtmp(:)-x(:,1,iarea)    !dynamic - line 2

    x        (:,2,iarea) = xtmp(:)                     !dynamic  -line 2
    dx       (:,2,iarea) = x_static(:,1,iarea)-xtmp(:) !dynamic - line 2
  end subroutine define_area4

  subroutine define_area3_center(i,j,iside,displ,base_vec,base_vtx,x, dx, x_static, dx_static, num_seg, num_seg_static,&
       x_start, dgam_vec,se_flux_center,displ_first_guess)
    implicit none
    integer, intent(in) :: i,j,iside
    integer, parameter :: num_area=5, num_sides=4, imin= 0, imax=nc+1
    integer, parameter :: num_seg_max=5
    real (kind=r8),    dimension(0:7       , imin:imax,imin:imax,num_sides), intent(inout) :: displ
    integer (kind=r8), dimension(1:2,11    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vec
    real (kind=r8),    dimension(1:2, 6    , imin:imax,imin:imax,num_sides), intent(inout) :: base_vtx

    real(KIND=r8),     dimension(2,num_seg_max,num_area), intent(inout) :: x, dx, x_static, dx_static
    integer,           dimension(num_area),               intent(inout) :: num_seg, num_seg_static
    real(KIND=r8),     dimension(2,8),                    intent(inout) :: x_start, dgam_vec
    real(KIND=r8) ,                                       intent(in   ) :: se_flux_center
    real(KIND=r8),     optional,                          intent(out)   :: displ_first_guess

    real (kind=r8)    , dimension(2,3) :: xdep !departure points
    real (kind=r8)                     :: gamma
    integer :: iarea
    !
    !                 xdep(2)
    !                 ______X______
    !        ||      /             \      ||
    !        ||  *--/               \--*  ||
    !        || /xdep(1)         xdep(3)\ ||
    !        ||/                         \||
    !  ========================================
    !        ||                           ||
    !
    !
    ! compute departure points (xdep(1) is left; xdep(3) is right and xdep(2) is midway
    !

    xdep(:,1) = base_vtx(:,1,i,j,iside)+&
         displ(0,i,j,iside)*base_vec(:,1,i,j,iside)+displ(3,i,j,iside)*base_vec(:,3,i,j,iside)
    xdep(:,3) = base_vtx(:,2,i,j,iside)+&
         displ(1,i,j,iside)*base_vec(:,1,i,j,iside)+displ(2,i,j,iside)*base_vec(:,2,i,j,iside)
    xdep(:,2) = 0.5_r8*(xdep(:,1)+xdep(:,3))

    gamma= se_flux_center
    x_start(:,1) = ABS(base_vec(:,3,i,j,iside))*((xdep(:,2)-base_vtx(:,1,i,j,iside)))+&
         base_vtx(:,1,i,j,iside) !xdep(2) - midway between departure points projected to side 1

    dgam_vec(:,1) = gamma*base_vec(:,1,i,j,iside)

    if (present(displ_first_guess)) displ_first_guess = gamma

    xdep(:,2)     = x_start(:,1)+dgam_vec(:,1)
    iarea                  = 3
    num_seg       (iarea)  = 2
    num_seg_static(iarea)  = 3

    !                 ______X______
    !        ||    2 /             \ 3    ||
    !        ||  *--/               \--*  ||
    !        || /                       \ ||
    !        ||/ 1          5           4\||
    !  ========================================
    !        ||                           ||
    !
    x_static (:,1,iarea) = base_vtx(:,1,i,j,iside)       !static  - line 1
    dx_static(:,1,iarea) = xdep(:,1)-x_static(:,1,iarea) !static  - line 1

    x        (:,1,iarea) = xdep(:,1)                     !static  - line 2
    dx       (:,1,iarea) = xdep(:,2)-x(:,1,iarea)        !dynamic - line 2

    x        (:,2,iarea) = xdep(:,2)                     !dynamic - line 3
    dx       (:,2,iarea) = xdep(:,3)-x(:,2,iarea)        !dynamic - line 3

    x_static (:,2,iarea) = xdep(:,3)                                  !static  - line 4
    dx_static(:,2,iarea) = base_vtx(:,2,i,j,iside)-x_static(:,2,iarea)!static  - line 4

    x_static (:,3,iarea) = base_vtx(:,2,i,j,iside)                         !static - line 5
    dx_static(:,3,iarea) = base_vtx(:,1,i,j,iside)-base_vtx(:,2,i,j,iside) !static - line 5

  end subroutine define_area3_center
end module fvm_consistent_se_cslam
