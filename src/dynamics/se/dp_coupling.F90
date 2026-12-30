module dp_coupling

!-------------------------------------------------------------------------------
! dynamics - physics coupling module
!-------------------------------------------------------------------------------

use shr_kind_mod,   only: r8=>shr_kind_r8
use ppgrid,         only: begchunk, endchunk, pcols, pver, pverp
use constituents,   only: pcnst, cnst_type

use spmd_dyn,       only: local_dp_map
use spmd_utils,     only: iam
use dyn_grid,       only: TimeLevel, edgebuf
use dyn_comp,       only: dyn_export_t, dyn_import_t

use physics_types,  only: physics_state, physics_tend, physics_cnst_limit
use phys_grid,      only: get_ncols_p
use phys_grid,      only: get_dyn_col_p, columns_on_task, get_chunk_info_p, phys_columns_on_task
use physics_buffer, only: physics_buffer_desc, pbuf_get_chunk, pbuf_get_field

use dp_mapping,     only: nphys_pts

use perf_mod,       only: t_startf, t_stopf
use cam_abortutils, only: endrun

use parallel_mod,   only: par
use thread_mod,     only: horz_num_threads, max_num_threads
use hybrid_mod,     only: config_thread_region, get_loop_ranges, hybrid_t
use dimensions_mod, only: np, nelemd, nlev, qsize, ntrac, fv_nphys

use dof_mod,        only: UniquePoints, PutUniquePoints
use element_mod,    only: element_t

implicit none
private
save

public :: d_p_coupling, p_d_coupling

real (kind=r8), allocatable :: q_prev(:,:,:,:) ! Previous Q for computing tendencies

!=========================================================================================
CONTAINS
!=========================================================================================

subroutine d_p_coupling(phys_state, phys_tend,  pbuf2d, dyn_out)

   ! Convert the dynamics output state into the physics input state.
   ! Note that all pressures and tracer mixing ratios coming from the dycore are based on
   ! dry air mass.

   use gravity_waves_sources,  only: gws_src_fnct,gws_src_vort
   use dyn_comp,               only: frontgf_idx, frontga_idx, vort4gw_idx
   use phys_control,           only: use_gw_front, use_gw_front_igw,  use_gw_movmtn
   use hycoef,                 only: hyai, ps0
   use fvm_mapping,            only: dyn2phys_vector, dyn2phys_all_vars
   use se_dyn_time_mod,        only: timelevel_qdp
   use control_mod,            only: qsplit
   use test_fvm_mapping,       only: test_mapping_overwrite_dyn_state, test_mapping_output_phys_state
   use prim_advance_mod,       only: tot_energy_dyn
   ! arguments
   type(dyn_export_t),  intent(inout)                               :: dyn_out             ! dynamics export
   type(physics_buffer_desc), pointer                               :: pbuf2d(:,:)
   type(physics_state), intent(inout), dimension(begchunk:endchunk) :: phys_state
   type(physics_tend ), intent(inout), dimension(begchunk:endchunk) :: phys_tend


   ! LOCAL VARIABLES
   type(element_t), pointer     :: elem(:)             ! pointer to dyn_out element array
   integer                      :: ie                  ! indices over elements
   integer                      :: lchnk, icol, ilyr   ! indices over chunks, columns, layers

   real (kind=r8),  allocatable :: ps_tmp(:,:)         ! temp array to hold ps
   real (kind=r8),  allocatable :: dp3d_tmp(:,:,:)     ! temp array to hold dp3d
   real (kind=r8),  allocatable :: phis_tmp(:,:)       ! temp array to hold phis
   real (kind=r8),  allocatable :: T_tmp(:,:,:)        ! temp array to hold T
   real (kind=r8),  allocatable :: uv_tmp(:,:,:,:)     ! temp array to hold u and v
   real (kind=r8),  allocatable :: q_tmp(:,:,:,:)      ! temp to hold advected constituents
   real (kind=r8),  allocatable :: omega_tmp(:,:,:)    ! temp array to hold omega

   ! Frontogenesis
   real (kind=r8),  allocatable :: frontgf(:,:,:)      ! temp arrays to hold frontogenesis
   real (kind=r8),  allocatable :: frontga(:,:,:)      ! function (frontgf) and angle (frontga)
   real (kind=r8),  allocatable :: frontgf_phys(:,:,:)
   real (kind=r8),  allocatable :: frontga_phys(:,:,:)

   ! Vorticity
   real (kind=r8),  allocatable :: vort4gw(:,:,:)      ! temp arrays to hold vorticity
   real (kind=r8),  allocatable :: vort4gw_phys(:,:,:)


                                                        ! Pointers to pbuf
   real (kind=r8),  pointer     :: pbuf_frontgf(:,:)
   real (kind=r8),  pointer     :: pbuf_frontga(:,:)
   real (kind=r8),  pointer     :: pbuf_vort4gw(:,:)

   integer                      :: ncols, ierr
   integer                      :: col_ind, blk_ind(1), m
   integer                      :: nphys

   real (kind=r8),  allocatable :: qgll(:,:,:,:)
   real (kind=r8)               :: inv_dp3d(np,np,nlev)
   integer                      :: tl_f, tl_qdp_np0, tl_qdp_np1

   type(physics_buffer_desc), pointer :: pbuf_chnk(:)
   !----------------------------------------------------------------------------

   if (.not. local_dp_map) then
      call endrun('d_p_coupling: Weak scaling does not support load balancing')
   end if

   elem => dyn_out%elem
   tl_f = TimeLevel%n0
   call TimeLevel_Qdp(TimeLevel, qsplit, tl_qdp_np0,tl_qdp_np1)

   nullify(pbuf_chnk)
   nullify(pbuf_frontgf)
   nullify(pbuf_frontga)
   nullify(pbuf_vort4gw)



   if (fv_nphys > 0) then
      nphys = fv_nphys
   else
     allocate(qgll(np,np,nlev,pcnst))
     nphys = np
   end if

   ! Allocate temporary arrays to hold data for physics decomposition
   allocate(ps_tmp(nphys_pts,nelemd))
   allocate(dp3d_tmp(nphys_pts,pver,nelemd))
   allocate(phis_tmp(nphys_pts,nelemd))
   allocate(T_tmp(nphys_pts,pver,nelemd))
   allocate(uv_tmp(nphys_pts,2,pver,nelemd))
   allocate(q_tmp(nphys_pts,pver,pcnst,nelemd))
   allocate(omega_tmp(nphys_pts,pver,nelemd))

   call tot_energy_dyn(elem,dyn_out%fvm, 1, nelemd,tl_f , tl_qdp_np0,'dBF')

   if (use_gw_front .or. use_gw_front_igw) then
      allocate(frontgf(nphys_pts,pver,nelemd), stat=ierr)
      if (ierr /= 0) call endrun("dp_coupling: Allocate of frontgf failed.")
      allocate(frontga(nphys_pts,pver,nelemd), stat=ierr)
      if (ierr /= 0) call endrun("dp_coupling: Allocate of frontga failed.")
   end if
   if (use_gw_movmtn) then
      allocate(vort4gw(nphys_pts,pver,nelemd), stat=ierr)
      if (ierr /= 0) call endrun("dp_coupling: Allocate of vort4gw failed.")
   end if

   if (iam < par%nprocs) then
      if (use_gw_front .or. use_gw_front_igw ) then
         call t_startf('gws_src_fnct')
         call gws_src_fnct(elem, tl_f, tl_qdp_np0, frontgf, frontga, nphys)
         call t_stopf('gws_src_fnct')
      end if
      if (use_gw_movmtn ) then
         call t_startf('gws_src_vort')
         call gws_src_vort(elem, tl_f, tl_qdp_np0, vort4gw, nphys)
         call t_stopf('gws_src_vort')
      end if

      if (fv_nphys > 0) then
         call test_mapping_overwrite_dyn_state(elem,dyn_out%fvm)
         !******************************************************************
         ! physics runs on an FVM grid: map GLL vars to physics grid
         !******************************************************************
         call t_startf('dyn2phys')
         ! note that the fvm halo has been filled in prim_run_subcycle
         ! if physics grid resolution is not equal to fvm resolution
         call dyn2phys_all_vars(1,nelemd,elem, dyn_out%fvm,&
              pcnst,hyai(1)*ps0,tl_f,                      &
              ! output
              dp3d_tmp, ps_tmp, q_tmp, T_tmp,              &
              omega_tmp, phis_tmp                          &
              )
         do ie = 1, nelemd
            uv_tmp(:,:,:,ie) = &
               dyn2phys_vector(elem(ie)%state%v(:,:,:,:,tl_f),elem(ie))
         end do
         call t_stopf('dyn2phys')
      else

         !******************************************************************
         ! Physics runs on GLL grid: collect unique points before mapping to
         ! physics decomposition
         !******************************************************************

         if (qsize < pcnst) then
            call endrun('d_p_coupling: Fewer GLL tracers advected than required')
         end if

         call t_startf('UniquePoints')
         do ie = 1, nelemd
           inv_dp3d(:,:,:) = 1.0_r8/elem(ie)%state%dp3d(:,:,:,tl_f)
           do m=1,pcnst
             qgll(:,:,:,m) = elem(ie)%state%Qdp(:,:,:,m,tl_qdp_np0)*inv_dp3d(:,:,:)
           end do
            ncols = elem(ie)%idxP%NumUniquePts
            call UniquePoints(elem(ie)%idxP, elem(ie)%state%psdry(:,:), ps_tmp(1:ncols,ie))
            call UniquePoints(elem(ie)%idxP, nlev, elem(ie)%state%dp3d(:,:,:,tl_f), dp3d_tmp(1:ncols,:,ie))
            call UniquePoints(elem(ie)%idxP, nlev, elem(ie)%state%T(:,:,:,tl_f), T_tmp(1:ncols,:,ie))
            call UniquePoints(elem(ie)%idxV, 2, nlev, elem(ie)%state%V(:,:,:,:,tl_f), uv_tmp(1:ncols,:,:,ie))
            call UniquePoints(elem(ie)%idxV, nlev, elem(ie)%derived%omega, omega_tmp(1:ncols,:,ie))

            call UniquePoints(elem(ie)%idxP, elem(ie)%state%phis, phis_tmp(1:ncols,ie))
            call UniquePoints(elem(ie)%idxP, nlev, pcnst, qgll,Q_tmp(1:ncols,:,:,ie))
         end do
         call t_stopf('UniquePoints')

      end if ! if fv_nphys>0

   else

      ps_tmp(:,:)      = 0._r8
      T_tmp(:,:,:)     = 0._r8
      uv_tmp(:,:,:,:)  = 0._r8
      omega_tmp(:,:,:) = 0._r8
      phis_tmp(:,:)    = 0._r8
      Q_tmp(:,:,:,:)   = 0._r8

      if (use_gw_front .or. use_gw_front_igw) then
         frontgf(:,:,:) = 0._r8
         frontga(:,:,:) = 0._r8
      end if
      if (use_gw_movmtn) then
         vort4gw(:,:,:) = 0._r8
      end if

   endif ! iam < par%nprocs

   if (fv_nphys < 1) then
      deallocate(qgll)
   end if

   ! q_prev is for saving the tracer fields for calculating tendencies;
   ! it is fully overwritten below for all active columns before any use,
   ! and the pcols padding columns are never read, so it is not zeroed here
   if (.not. allocated(q_prev)) then
      allocate(q_prev(pcols,pver,pcnst,begchunk:endchunk))
   end if

   call t_startf('dpcopy')
   if (use_gw_front .or. use_gw_front_igw) then
      allocate(frontgf_phys(pcols, pver, begchunk:endchunk))
      allocate(frontga_phys(pcols, pver, begchunk:endchunk))
   end if
   if (use_gw_movmtn) then
      allocate(vort4gw_phys(pcols, pver, begchunk:endchunk))
   end if
   !$omp parallel do num_threads(max_num_threads) private (col_ind, lchnk, icol, ie, blk_ind, ilyr, m)
   do col_ind = 1, phys_columns_on_task
      call get_dyn_col_p(col_ind, ie, blk_ind)
      call get_chunk_info_p(col_ind, lchnk, icol)
      phys_state(lchnk)%ps(icol)   = ps_tmp(blk_ind(1), ie)
      phys_state(lchnk)%phis(icol) = phis_tmp(blk_ind(1), ie)
      do ilyr = 1, pver
         phys_state(lchnk)%pdel(icol, ilyr)  = dp3d_tmp(blk_ind(1), ilyr, ie)
         phys_state(lchnk)%t(icol, ilyr)     = T_tmp(blk_ind(1), ilyr, ie)
         phys_state(lchnk)%u(icol, ilyr)     = uv_tmp(blk_ind(1), 1, ilyr, ie)
         phys_state(lchnk)%v(icol, ilyr)     = uv_tmp(blk_ind(1), 2, ilyr, ie)
         phys_state(lchnk)%omega(icol, ilyr) = omega_tmp(blk_ind(1), ilyr, ie)

         if (use_gw_front .or. use_gw_front_igw) then
            frontgf_phys(icol, ilyr, lchnk) = frontgf(blk_ind(1), ilyr, ie)
            frontga_phys(icol, ilyr, lchnk) = frontga(blk_ind(1), ilyr, ie)
         end if
         if (use_gw_movmtn) then
            vort4gw_phys(icol, ilyr, lchnk) = vort4gw(blk_ind(1), ilyr, ie)
         end if
      end do

      do m = 1, pcnst
         do ilyr = 1, pver
            phys_state(lchnk)%q(icol, ilyr,m) = Q_tmp(blk_ind(1), ilyr,m, ie)
         end do
      end do
   end do
   if (use_gw_front .or. use_gw_front_igw) then
      !$omp parallel do num_threads(max_num_threads) private (lchnk, ncols, icol, ilyr, pbuf_chnk, pbuf_frontgf, pbuf_frontga)
      do lchnk = begchunk, endchunk
         ncols = get_ncols_p(lchnk)
         pbuf_chnk => pbuf_get_chunk(pbuf2d, lchnk)
         call pbuf_get_field(pbuf_chnk, frontgf_idx, pbuf_frontgf)
         call pbuf_get_field(pbuf_chnk, frontga_idx, pbuf_frontga)
         do icol = 1, ncols
            do ilyr = 1, pver
               pbuf_frontgf(icol, ilyr) = frontgf_phys(icol, ilyr, lchnk)
               pbuf_frontga(icol, ilyr) = frontga_phys(icol, ilyr, lchnk)
            end do
         end do
      end do
      deallocate(frontgf_phys)
      deallocate(frontga_phys)
   end if
   if (use_gw_movmtn) then
      !$omp parallel do num_threads(max_num_threads) private (lchnk, ncols, icol, ilyr, pbuf_chnk, pbuf_vort4gw)
      do lchnk = begchunk, endchunk
         ncols = get_ncols_p(lchnk)
         pbuf_chnk => pbuf_get_chunk(pbuf2d, lchnk)
         call pbuf_get_field(pbuf_chnk, vort4gw_idx, pbuf_vort4gw)
         do icol = 1, ncols
            do ilyr = 1, pver
               pbuf_vort4gw(icol, ilyr) = vort4gw_phys(icol, ilyr, lchnk)
            end do
         end do
      end do
      deallocate(vort4gw_phys)
   end if

   call t_stopf('dpcopy')

   ! Save the tracer fields input to physics package for calculating tendencies
   ! The mixing ratios are all dry at this point.
   do lchnk = begchunk, endchunk
      ncols = phys_state(lchnk)%ncol
      q_prev(1:ncols,1:pver,1:pcnst,lchnk) = phys_state(lchnk)%q(1:ncols,1:pver,1:pcnst)
   end do
   call test_mapping_output_phys_state(phys_state,dyn_out%fvm)

   ! Deallocate the temporary arrays
   deallocate(ps_tmp)
   deallocate(dp3d_tmp)
   deallocate(phis_tmp)
   deallocate(T_tmp)
   deallocate(uv_tmp)
   deallocate(q_tmp)
   deallocate(omega_tmp)

   ! ps, pdel, and q in phys_state are all dry at this point.  After return from derived_phys_dry
   ! ps and pdel include water vapor only, and the 'wet' constituents have been converted to wet mmr.
   call t_startf('derived_phys')
   call derived_phys_dry(phys_state, phys_tend, pbuf2d)
   call t_stopf('derived_phys')

  !$omp parallel do num_threads(max_num_threads) private (lchnk, ncols, ilyr, icol)
   do lchnk = begchunk, endchunk
      ncols=get_ncols_p(lchnk)
      if (pcols > ncols) then
         phys_state(lchnk)%phis(ncols+1:) = 0.0_r8
      end if
   end do
end subroutine d_p_coupling

!=========================================================================================

subroutine p_d_coupling(phys_state, phys_tend, dyn_in, tl_f, tl_qdp)

   ! Convert the physics output state into the dynamics input state.

   use phys_grid,        only: get_dyn_col_p, columns_on_task, get_chunk_info_p, phys_columns_on_task
   use bndry_mod,        only: bndry_exchange
   use edge_mod,         only: edgeVpack, edgeVunpack
   use fvm_mapping,      only: phys2dyn_forcings_fvm
   use test_fvm_mapping, only: test_mapping_overwrite_tendencies
   use test_fvm_mapping, only: test_mapping_output_mapped_tendencies
   use dimensions_mod,   only: use_cslam
   use control_mod,      only: gll_advect_q
   ! arguments
   type(physics_state), intent(inout), dimension(begchunk:endchunk) :: phys_state
   type(physics_tend),  intent(inout), dimension(begchunk:endchunk) :: phys_tend
   integer,             intent(in)                                  :: tl_qdp, tl_f
   type(dyn_import_t),  intent(inout)                               :: dyn_in
   type(hybrid_t)                                                   :: hybrid

   ! LOCAL VARIABLES
   integer                      :: ncols             ! index
   type(element_t), pointer     :: elem(:)           ! pointer to dyn_in element array
   integer                      :: ie                ! index for elements
   integer                      :: col_ind           ! index over columns
   integer                      :: blk_ind(1)        ! element offset
   integer                      :: lchnk, icol, ilyr ! indices for chunk, column, layer

   real (kind=r8),  allocatable :: dp_phys(:,:,:)    ! temp array to hold dp on physics grid
   real (kind=r8),  allocatable :: T_tmp(:,:,:)      ! temp array to hold T
   real (kind=r8),  allocatable :: dq_tmp(:,:,:,:)   ! temp array to hold q
   real (kind=r8),  allocatable :: uv_tmp(:,:,:,:)   ! temp array to hold uv
   integer                      :: m, i, j, k

   real (kind=r8)               :: factor_tmp(pcols,pver)
   integer                      :: num_trac
   integer                      :: nets, nete
   integer                      :: kptr, ii
   !----------------------------------------------------------------------------

   if (.not. local_dp_map) then
      call endrun('p_d_coupling: Weak scaling does not support load balancing')
   end if

   if (iam < par%nprocs) then
      elem => dyn_in%elem
   else
      nullify(elem)
   end if

   allocate(T_tmp(nphys_pts,pver,nelemd))
   allocate(uv_tmp(nphys_pts,2,pver,nelemd))
   allocate(dp_phys(nphys_pts,pver,nelemd))

   ! dq_tmp and the zero initialization are kept only for physics on the GLL
   ! grid. On a physics grid every point of every element is a physics column,
   ! so pd_copy assigns all of T_tmp and uv_tmp (as it does dp_phys), and the
   ! tracer increment is written directly into fvm%fc_phys.
   if (fv_nphys == 0) then
      allocate(dq_tmp(nphys_pts,pver,pcnst,nelemd))
      T_tmp  = 0.0_r8
      uv_tmp = 0.0_r8
      dq_tmp = 0.0_r8
   end if

   if (.not. allocated(q_prev)) then
      call endrun('p_d_coupling: q_prev not allocated')
   end if

   ! Convert wet to dry mixing ratios and modify the physics temperature
   ! tendency to be thermodynamically consistent with the dycore.
   ! The conversion factor is computed once per column and the constituent
   ! loop is outermost so q is walked contiguously.
   !$omp parallel do num_threads(max_num_threads) private (lchnk, ncols, icol, ilyr, m, factor_tmp)
   do lchnk = begchunk, endchunk
      ncols = get_ncols_p(lchnk)
      do ilyr = 1, pver
         do icol = 1, ncols
            ! conversion factor from wet to dry mixing ratio
            factor_tmp(icol,ilyr) = phys_state(lchnk)%pdel(icol,ilyr)/phys_state(lchnk)%pdeldry(icol,ilyr)
         end do
      end do
      do m = 1, pcnst
         if (cnst_type(m) == 'wet') then
            do ilyr = 1, pver
               do icol = 1, ncols
                  phys_state(lchnk)%q(icol,ilyr,m) = factor_tmp(icol,ilyr)*phys_state(lchnk)%q(icol,ilyr,m)
               end do
            end do
         end if
      end do
    end do

   call t_startf('pd_copy')
   num_trac = max(qsize,ntrac)
   !$omp parallel do num_threads(max_num_threads) private (col_ind, lchnk, ncols, icol, ie, blk_ind, ilyr, m, i, j)
   do col_ind = 1, phys_columns_on_task
      call get_dyn_col_p(col_ind, ie, blk_ind)
      call get_chunk_info_p(col_ind, lchnk, icol)
      ncols = get_ncols_p(lchnk)

      ! test code -- does nothing unless cpp macro debug_coupling is defined.
      call test_mapping_overwrite_tendencies(phys_state(lchnk),            &
           phys_tend(lchnk), ncols, lchnk, q_prev(1:ncols,:,:,lchnk),      &
           dyn_in%fvm)

      do ilyr = 1, pver
         dp_phys(blk_ind(1),ilyr,ie)  = phys_state(lchnk)%pdeldry(icol,ilyr)
         T_tmp(blk_ind(1),ilyr,ie)    = phys_tend(lchnk)%dtdt(icol,ilyr)
         uv_tmp(blk_ind(1),1,ilyr,ie) = phys_tend(lchnk)%dudt(icol,ilyr)
         uv_tmp(blk_ind(1),2,ilyr,ie) = phys_tend(lchnk)%dvdt(icol,ilyr)
      end do
      if (fv_nphys > 0) then
         ! Write the tracer increment directly into fvm%fc_phys. No
         ! iam < par%nprocs guard is needed: tasks without elements have
         ! phys_columns_on_task = 0, so this loop does not execute there.
         j = (blk_ind(1)-1)/fv_nphys + 1
         i = blk_ind(1) - (j-1)*fv_nphys
         do m = 1, num_trac
            do ilyr = 1, pver
               dyn_in%fvm(ie)%fc_phys(i,j,ilyr,m) =                           &
                    (phys_state(lchnk)%q(icol,ilyr,m) - q_prev(icol,ilyr,m,lchnk))
            end do
         end do
      else
         do ilyr = 1, pver
            do m = 1, pcnst
               dq_tmp(blk_ind(1),ilyr,m,ie) =                                 &
                    (phys_state(lchnk)%q(icol,ilyr,m) - q_prev(icol,ilyr,m,lchnk))
            end do
         end do
      end if
   end do
   call t_stopf('pd_copy')

   if (iam < par%nprocs) then

      if (fv_nphys > 0) then

         ! put forcings into fvm structure
         do ie = 1, nelemd
            do j = 1, fv_nphys
               do i = 1, fv_nphys
                  ii = i + (j-1)*fv_nphys
                  dyn_in%fvm(ie)%ft(i,j,1:pver)                 = T_tmp(ii,1:pver,ie)
                  dyn_in%fvm(ie)%fm(i,j,1:2,1:pver)             = uv_tmp(ii,1:2,1:pver,ie)
                  dyn_in%fvm(ie)%dp_phys(i,j,1:pver)            = dp_phys(ii,1:pver,ie)
               end do
            end do
         end do

         !JMD $OMP PARALLEL NUM_THREADS(horz_num_threads), DEFAULT(SHARED), PRIVATE(hybrid,nets,nete,n)
         !JMD        hybrid = config_thread_region(par,'horizontal')
         hybrid = config_thread_region(par,'serial')
         call get_loop_ranges(hybrid,ibeg=nets,iend=nete)
         !
         ! high-order mapping of ft and fm using fvm technology
         !
         call t_startf('phys2dyn')
         call phys2dyn_forcings_fvm(elem, dyn_in%fvm, hybrid,nets,nete,ntrac==0, tl_f, tl_qdp)
         call t_stopf('phys2dyn')
      else

         call t_startf('putUniquePoints')

         !$omp parallel do num_threads(max_num_threads) private(ie,ncols)
         do ie = 1, nelemd
            ncols = elem(ie)%idxP%NumUniquePts
            call putUniquePoints(elem(ie)%idxP, nlev, T_tmp(1:ncols,:,ie),       &
               elem(ie)%derived%fT(:,:,:))
            call putUniquePoints(elem(ie)%idxV, 2, nlev, uv_tmp(1:ncols,:,:,ie), &
               elem(ie)%derived%fM(:,:,:,:))
            call putUniquePoints(elem(ie)%idxV, nlev,pcnst, dq_tmp(1:ncols,:,:,ie), &
               elem(ie)%derived%fQ(:,:,:,:))
         end do
         call t_stopf('putUniquePoints')
      end if
   end if

   deallocate(T_tmp)
   deallocate(uv_tmp)
   if (allocated(dq_tmp)) deallocate(dq_tmp)

   ! Boundary exchange for physics forcing terms.
   ! For physics on GLL grid, for points with duplicate degrees of freedom,
   ! putuniquepoints() set one of the element values and set the others to zero,
   ! so do a simple sum (boundary exchange with no weights).
   ! For physics grid, we interpolated into all points, so do weighted average.

   call t_startf('p_d_coupling:bndry_exchange')

   do ie = 1, nelemd
      if (fv_nphys > 0) then
         do k = 1, nlev
            dyn_in%elem(ie)%derived%FM(:,:,1,k) =                          &
                 dyn_in%elem(ie)%derived%FM(:,:,1,k) *                     &
                 dyn_in%elem(ie)%spheremp(:,:)
            dyn_in%elem(ie)%derived%FM(:,:,2,k) =                          &
                 dyn_in%elem(ie)%derived%FM(:,:,2,k) *                     &
                 dyn_in%elem(ie)%spheremp(:,:)
            dyn_in%elem(ie)%derived%FT(:,:,k) =                            &
                 dyn_in%elem(ie)%derived%FT(:,:,k) *                       &
                 dyn_in%elem(ie)%spheremp(:,:)
            if (gll_advect_q) then
               do m = 1, qsize
                  dyn_in%elem(ie)%derived%FQ(:,:,k,m) =                    &
                       dyn_in%elem(ie)%derived%FQ(:,:,k,m) *               &
                       dyn_in%elem(ie)%spheremp(:,:)
               end do
            end if
         end do
      end if
      kptr = 0
      call edgeVpack(edgebuf, dyn_in%elem(ie)%derived%FM(:,:,:,:), 2*nlev, kptr, ie)
      kptr = kptr + 2*nlev
      call edgeVpack(edgebuf, dyn_in%elem(ie)%derived%FT(:,:,:), nlev, kptr, ie)
      if (.not. use_cslam .or. gll_advect_q) then
         !
         ! if using CSLAM qdp is being overwritten with CSLAM values in the dynamics
         ! so no need to do boundary exchange of tracer tendency on GLL grid here
         ! (unless gll_advect_q, in which case the GLL tracers are forced via FQ too)
         !
         kptr = kptr + nlev
         call edgeVpack(edgebuf, dyn_in%elem(ie)%derived%FQ(:,:,:,:), nlev*qsize, kptr, ie)
      end if
   end do

   if (iam < par%nprocs) then
     call bndry_exchange(par, edgebuf, location='p_d_coupling')
   end if

   do ie = 1, nelemd
      kptr = 0
      call edgeVunpack(edgebuf, dyn_in%elem(ie)%derived%FM(:,:,:,:), 2*nlev, kptr, ie)
      kptr = kptr + 2*nlev
      call edgeVunpack(edgebuf, dyn_in%elem(ie)%derived%FT(:,:,:), nlev, kptr, ie)
      kptr = kptr + nlev
      if (.not. use_cslam .or. gll_advect_q) then
         call edgeVunpack(edgebuf, dyn_in%elem(ie)%derived%FQ(:,:,:,:), nlev*qsize, kptr, ie)
      end if
      if (fv_nphys > 0) then
         do k = 1, nlev
            dyn_in%elem(ie)%derived%FM(:,:,1,k) =                             &
                 dyn_in%elem(ie)%derived%FM(:,:,1,k) *                        &
                 dyn_in%elem(ie)%rspheremp(:,:)
            dyn_in%elem(ie)%derived%FM(:,:,2,k) =                             &
                 dyn_in%elem(ie)%derived%FM(:,:,2,k) *                        &
                 dyn_in%elem(ie)%rspheremp(:,:)
            dyn_in%elem(ie)%derived%FT(:,:,k) =                               &
                 dyn_in%elem(ie)%derived%FT(:,:,k) *                          &
                 dyn_in%elem(ie)%rspheremp(:,:)
            if (gll_advect_q) then
               do m = 1, qsize
                  dyn_in%elem(ie)%derived%FQ(:,:,k,m) =                       &
                       dyn_in%elem(ie)%derived%FQ(:,:,k,m) *                  &
                       dyn_in%elem(ie)%rspheremp(:,:)
               end do
            end if
         end do
      end if
   end do
   call t_stopf('p_d_coupling:bndry_exchange')

   if (iam < par%nprocs .and. fv_nphys > 0) then
      call test_mapping_output_mapped_tendencies(dyn_in%fvm(1:nelemd), elem(1:nelemd), &
                                                 1, nelemd, tl_f, tl_qdp)
   end if
end subroutine p_d_coupling

!=========================================================================================

subroutine derived_phys_dry(phys_state, phys_tend, pbuf2d)

   ! The ps, pdel, and q components of phys_state are all dry on input.
   ! On output the psdry and pdeldry components are initialized; ps and pdel are
   ! updated to contain contribution from water vapor only; the 'wet' constituent
   ! mixing ratios are converted to a wet basis.  Initialize geopotential heights.
   ! Finally compute energy and water column integrals of the physics input state.

   use constituents,    only: qmin
   use physconst,       only: gravit, zvir
   use cam_thermo,      only: cam_thermo_dry_air_update, cam_thermo_water_update
   use air_composition, only: thermodynamic_active_species_num
   use air_composition, only: thermodynamic_active_species_idx
   use air_composition, only: cpairv, rairv, cappav, dry_air_species_num
   use shr_const_mod,   only: shr_const_rwv
   use phys_control,    only: waccmx_is
   use geopotential,    only: geopotential_t
   use static_energy,   only: update_dry_static_energy_run
   use check_energy,    only: check_energy_timestep_init
   use hycoef,          only: hyai, ps0
   use shr_vmath_mod,   only: shr_vmath_log
   use qneg_module,     only: qneg3
   use dyn_tests_utils, only: vc_dry_pressure
   use shr_kind_mod,    only: shr_kind_cx
   ! arguments
   type(physics_state), intent(inout), dimension(begchunk:endchunk) :: phys_state
   type(physics_tend ), intent(inout), dimension(begchunk:endchunk) :: phys_tend
   type(physics_buffer_desc), pointer :: pbuf2d(:,:)

   ! local variables
   integer :: lchnk

   real(r8) :: zvirv(pcols,pver)    ! Local zvir array pointer
   real(r8) :: factor_array(pcols,nlev)

   integer :: m, i, k, ncol, m_cnst
   type(physics_buffer_desc), pointer :: pbuf_chnk(:)

   !Needed for "update_dry_static_energy" CCPP scheme
   integer :: errflg
   character(len=shr_kind_cx) :: errmsg
   !----------------------------------------------------------------------------

   ! Evaluate derived quantities

   !!$omp parallel do num_threads(horz_num_threads) private (lchnk, ncol, k, i, m , zvirv, pbuf_chnk, factor_array)
   do lchnk = begchunk,endchunk

      ncol = get_ncols_p(lchnk)

      ! dry pressure variables

      do i = 1, ncol
         phys_state(lchnk)%psdry(i) = hyai(1)*ps0 + sum(phys_state(lchnk)%pdel(i,:))
      end do
      do i = 1, ncol
         phys_state(lchnk)%pintdry(i,1) = hyai(1)*ps0
      end do
      call shr_vmath_log(phys_state(lchnk)%pintdry(1:ncol,1), &
                         phys_state(lchnk)%lnpintdry(1:ncol,1),ncol)
      do k = 1, nlev
         do i = 1, ncol
            phys_state(lchnk)%pintdry(i,k+1) = phys_state(lchnk)%pintdry(i,k) + &
                                               phys_state(lchnk)%pdel(i,k)
         end do
         call shr_vmath_log(phys_state(lchnk)%pintdry(1:ncol,k+1),&
                            phys_state(lchnk)%lnpintdry(1:ncol,k+1),ncol)
      end do

      do k=1,nlev
         do i=1,ncol
            phys_state(lchnk)%pdeldry (i,k) = phys_state(lchnk)%pdel(i,k)
            phys_state(lchnk)%rpdeldry(i,k) = 1._r8/phys_state(lchnk)%pdeldry(i,k)
            phys_state(lchnk)%pmiddry (i,k) = 0.5D0*(phys_state(lchnk)%pintdry(i,k+1) + &
                                                     phys_state(lchnk)%pintdry(i,k))
         end do
         call shr_vmath_log(phys_state(lchnk)%pmiddry(1:ncol,k), &
                            phys_state(lchnk)%lnpmiddry(1:ncol,k),ncol)
      end do

      ! wet pressure variables (should be removed from physics!)
      factor_array(:,:) = 1.0_r8
      do m_cnst=dry_air_species_num + 1,thermodynamic_active_species_num
        m = thermodynamic_active_species_idx(m_cnst)
        do k=1,nlev
          do i=1,ncol
            ! at this point all q's are dry
            factor_array(i,k) = factor_array(i,k)+phys_state(lchnk)%q(i,k,m)
          end do
        end do
      end do

      do k=1,nlev
         do i=1,ncol
            phys_state(lchnk)%pdel (i,k) = phys_state(lchnk)%pdeldry(i,k)*factor_array(i,k)
         end do
      end do

      ! initialize vertical loop - model top pressure

      do i=1,ncol
         phys_state(lchnk)%ps(i)     = phys_state(lchnk)%pintdry(i,1)
         phys_state(lchnk)%pint(i,1) = phys_state(lchnk)%pintdry(i,1)
      end do
      do k = 1, nlev
         do i=1,ncol
            phys_state(lchnk)%pint(i,k+1) =  phys_state(lchnk)%pint(i,k)+phys_state(lchnk)%pdel(i,k)
            phys_state(lchnk)%pmid(i,k)   = (phys_state(lchnk)%pint(i,k+1)+phys_state(lchnk)%pint(i,k))/2._r8
            phys_state(lchnk)%ps  (i)     =  phys_state(lchnk)%ps(i) + phys_state(lchnk)%pdel(i,k)
         end do
         call shr_vmath_log(phys_state(lchnk)%pint(1:ncol,k),phys_state(lchnk)%lnpint(1:ncol,k),ncol)
         call shr_vmath_log(phys_state(lchnk)%pmid(1:ncol,k),phys_state(lchnk)%lnpmid(1:ncol,k),ncol)
      end do
      call shr_vmath_log(phys_state(lchnk)%pint(1:ncol,pverp),phys_state(lchnk)%lnpint(1:ncol,pverp),ncol)

      do k = 1, nlev
         do i = 1, ncol
            phys_state(lchnk)%rpdel(i,k)  = 1._r8/phys_state(lchnk)%pdel(i,k)
         end do
      end do

      !------------------------------------------------------------
      ! Apply limiters to mixing ratios of major species (waccmx)
      !------------------------------------------------------------
      if (dry_air_species_num>0) then
        call physics_cnst_limit( phys_state(lchnk) )
        !-----------------------------------------------------------------------------
        ! Call cam_thermo_dry_air_update to compute cpairv, rairv, mbarv, and cappav as
        ! constituent dependent variables.
        ! Compute molecular viscosity(kmvis) and conductivity(kmcnd).
        ! Fill local zvirv variable; calculated for WACCM-X.
        !-----------------------------------------------------------------------------
        call cam_thermo_dry_air_update(phys_state(lchnk)%q, phys_state(lchnk)%t, lchnk, ncol)
        zvirv(:,:) = shr_const_rwv / rairv(:,:,lchnk) -1._r8
      else
        zvirv(:,:) = zvir
      end if
      !
      ! update cp_dycore in module air_composition.
      ! (note: at this point q is dry)
      !
      call cam_thermo_water_update(phys_state(lchnk)%q(1:ncol,:,:), lchnk, ncol, vc_dry_pressure)
      do k = 1, nlev
         do i = 1, ncol
            phys_state(lchnk)%exner(i,k) = (phys_state(lchnk)%pint(i,pver+1) &
                                            / phys_state(lchnk)%pmid(i,k))**cappav(i,k,lchnk)
         end do
      end do
      !
      ! CAM physics: water tracers are moist; the rest dry
      !
      factor_array(1:ncol,1:nlev) = 1._r8/factor_array(1:ncol,1:nlev)
      do m = 1,pcnst
         if (cnst_type(m) == 'wet') then
            do k = 1, nlev
               do i = 1, ncol
                  phys_state(lchnk)%q(i,k,m) = factor_array(i,k)*phys_state(lchnk)%q(i,k,m)
               end do
            end do
         end if
      end do

      ! Ensure tracers are all positive
      call qneg3('D_P_COUPLING',lchnk  ,ncol    ,pcols   ,pver    , &
           1, pcnst, qmin  ,phys_state(lchnk)%q)

      ! Compute initial geopotential heights - based on full pressure
      call geopotential_t(phys_state(lchnk)%lnpint, phys_state(lchnk)%lnpmid  , phys_state(lchnk)%pint, &
         phys_state(lchnk)%pmid  , phys_state(lchnk)%pdel    , phys_state(lchnk)%rpdel                , &
         phys_state(lchnk)%t     , phys_state(lchnk)%q(:,:,:), rairv(:,:,lchnk), gravit, zvirv        , &
         phys_state(lchnk)%zi    , phys_state(lchnk)%zm      , ncol)
      ! Compute initial dry static energy, include surface geopotential
      call update_dry_static_energy_run(pver, gravit, phys_state(lchnk)%t(1:ncol,:),  &
                                        phys_state(lchnk)%zm(1:ncol,:),               &
                                        phys_state(lchnk)%phis(1:ncol),               &
                                        phys_state(lchnk)%s(1:ncol,:),                &
                                        cpairv(1:ncol,:,lchnk), errflg, errmsg)
      ! Compute energy and water integrals of input state
      pbuf_chnk => pbuf_get_chunk(pbuf2d, lchnk)
      call check_energy_timestep_init(phys_state(lchnk), phys_tend(lchnk), pbuf_chnk)


   end do  ! lchnk

end subroutine derived_phys_dry
end module dp_coupling
