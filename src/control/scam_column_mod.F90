module scam_column_mod

!-------------------------------------------------------------------------------
! SCAM: the column of a field on a netCDF or PIO file nearest a point, found on the
! field's own horizontal dimensions (lat_d/lon_d on ncol_d, otherwise lat/lon), and
! cached netCDF start/count for reading a field's column.
!-------------------------------------------------------------------------------

   use shr_kind_mod,     only: r8 => shr_kind_r8
   use shr_const_mod,    only: pi => shr_const_pi
   use cam_abortutils,   only: endrun
   use string_utils,     only: to_lower
   use scol_nearest_mod, only: scol_nearest, scol_nearest_latlon

   implicit none
   private
   save

   public :: scam_find_column   ! nearest column of a field with the given horizontal dims
   public :: scam_horiz_dims    ! horizontal dimensions of a variable on a netCDF file
   public :: scam_start_count   ! netCDF start/count of a field's column

   interface scam_find_column
      module procedure find_column_nc
      module procedure find_column_pio
   end interface scam_find_column

   interface scam_horiz_dims
      module procedure horiz_dims_nc
   end interface scam_horiz_dims

   integer, parameter :: namelen = 256

   ! columns found by scam_start_count, by file, field and target point
   type column_t
      integer  :: ncid = -1, varid = -1, latidx = 1, lonidx = 1, nh = 0
      real(r8) :: lat = 0._r8, lon = 0._r8
      character(len=namelen) :: hdims(2) = ' ', latdim = ' '
   end type column_t
   integer, parameter :: ncolumns = 1024
   type(column_t) :: columns(0:ncolumns)   ! entry 0: lookups past the end of the list
   integer        :: ncolumns_used = 0

!===============================================================================
contains
!===============================================================================

   subroutine coord_names(dimnames, latname, lonname)
      ! lat_d/lon_d on the GLL dimension ncol_d, otherwise lat/lon
      character(len=*), intent(in)  :: dimnames(:)
      character(len=*), intent(out) :: latname, lonname
      if (any(dimnames == 'ncol_d')) then
         latname = 'lat_d'
         lonname = 'lon_d'
      else
         latname = 'lat'
         lonname = 'lon'
      end if
   end subroutine coord_names

   subroutine search(dimnames, lats, lons, latdim, londim, tlat, tlon, clat, clon, &
        lat_idx, lon_idx, ok)
      ! one horizontal dimension: unstructured (the column in lon_idx); two: lat-lon
      character(len=*), intent(in)  :: dimnames(:), latdim, londim
      real(r8),         intent(in)  :: lats(:), lons(:), tlat, tlon
      real(r8),         intent(out) :: clat, clon
      integer,          intent(out) :: lat_idx, lon_idx
      logical,          intent(out) :: ok
      ok = any(dimnames == latdim) .and. any(dimnames == londim)
      if (ok .and. size(dimnames) == 1) ok = size(lats) == size(lons)
      if (.not. ok) return
      if (size(dimnames) == 1) then
         lon_idx = scol_nearest(lats, lons, tlat, tlon)
         lat_idx = 1
         clat = lats(lon_idx)
         clon = lons(lon_idx)
      else
         call scol_nearest_latlon(lats, lons, tlat, tlon, lat_idx, lon_idx)
         clat = lats(lat_idx)
         clon = lons(lon_idx)
      end if
   end subroutine search

   subroutine finish(ok, found, dimnames)
      logical,           intent(in)  :: ok
      logical, optional, intent(out) :: found
      character(len=*),  intent(in)  :: dimnames(:)
      if (present(found)) then
         found = ok
      else if (.not. ok) then
         call endrun('scam_find_column: no lat/lon coordinates for dimension '//trim(dimnames(1)))
      end if
   end subroutine finish

   logical function is_radians(units)
      character(len=*), intent(in) :: units
      character(len=namelen) :: u
      u = to_lower(units)
      is_radians = (trim(u) == 'radians' .or. trim(u) == 'radian' .or. trim(u) == 'rad')
   end function is_radians

   subroutine scam_start_count(ncid, varid, tlat, tlon, timeidx, start, count, nlev, ok)
      ! netCDF start/count for the column of varid nearest (tlat, tlon): all levels, one time
      use netcdf, only: nf90_inquire_variable, nf90_inquire_dimension, nf90_max_var_dims
      integer,           intent(in)  :: ncid, varid, timeidx
      real(r8),          intent(in)  :: tlat, tlon
      integer,           intent(out) :: start(:), count(:)
      integer, optional, intent(out) :: nlev   ! levels of the field (1 if none)
      logical, optional, intent(out) :: ok     ! every dimension recognized
      integer :: ic, i, nd, n, st, dimids(nf90_max_var_dims)
      logical :: known
      character(len=namelen) :: vname, dname
      st = nf90_inquire_variable(ncid, varid, name=vname, ndims=nd, dimids=dimids)
      if (nd == 0) call endrun('scam_start_count: '//trim(vname)//' has no dimensions')
      ic = column_of(ncid, varid, vname, tlat, tlon)
      start = 1; count = 1
      if (present(nlev)) nlev = 1
      if (present(ok)) ok = .true.
      do i = 1, nd
         st = nf90_inquire_dimension(ncid, dimids(i), name=dname, len=n)
         known = .true.
         if (columns(ic)%nh == 2 .and. dname == columns(ic)%latdim) then
            start(i) = columns(ic)%latidx
         else if (any(columns(ic)%hdims(1:columns(ic)%nh) == dname)) then
            start(i) = columns(ic)%lonidx
         else if (dname == 'lev' .or. dname == 'ilev') then
            count(i) = n
            if (present(nlev)) nlev = n
         else if (dname == 'time' .or. dname == 'tsec') then
            start(i) = timeidx
         else
            known = .false.
         end if
         if (present(ok)) ok = ok .and. known
      end do
   end subroutine scam_start_count

   integer function column_of(ncid, varid, vname, tlat, tlon)
      ! entry in columns(:) for this file, field and point; searched once
      integer,          intent(in) :: ncid, varid
      character(len=*), intent(in) :: vname
      real(r8),         intent(in) :: tlat, tlon
      integer :: i
      logical :: found
      do i = 1, ncolumns_used
         if (columns(i)%ncid == ncid .and. columns(i)%varid == varid .and. &
             columns(i)%lat == tlat .and. columns(i)%lon == tlon) then
            column_of = i
            return
         end if
      end do
      if (ncolumns_used < ncolumns) then
         ncolumns_used = ncolumns_used + 1
         column_of = ncolumns_used
      else
         column_of = 0
      end if
      columns(column_of) = column_t(ncid=ncid, varid=varid, lat=tlat, lon=tlon)
      call horiz_dims_nc(ncid, vname, columns(column_of)%hdims, columns(column_of)%nh, found)
      if (found) then
         call find_column_nc(ncid, columns(column_of)%hdims(1:columns(column_of)%nh), tlat, &
              tlon, lat_idx=columns(column_of)%latidx, lon_idx=columns(column_of)%lonidx, &
              lat_dimname=columns(column_of)%latdim)
      else
         columns(column_of)%nh = 0
      end if
   end function column_of

   !============================================================================
   ! netCDF
   !============================================================================
   subroutine coord_nc(ncid, name, vals, dimname, ok)
      ! a 1-D coordinate variable (degrees) and its dimension
      use netcdf, only: nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension, &
                        nf90_get_var, nf90_get_att, nf90_noerr, nf90_max_var_dims
      integer,               intent(in)  :: ncid
      character(len=*),      intent(in)  :: name
      real(r8), allocatable, intent(out) :: vals(:)
      character(len=*),      intent(out) :: dimname
      logical,               intent(out) :: ok
      integer :: vid, nd, n, st, dimids(nf90_max_var_dims)
      character(len=namelen) :: units
      ok = .false.
      dimname = ' '
      if (nf90_inq_varid(ncid, name, vid) /= nf90_noerr) return
      if (nf90_inquire_variable(ncid, vid, ndims=nd, dimids=dimids) /= nf90_noerr) return
      if (nd /= 1) return
      st = nf90_inquire_dimension(ncid, dimids(1), name=dimname, len=n)
      allocate(vals(n), stat=st)
      if (st /= 0) call endrun('scam_column_mod: cannot allocate vals for '//trim(name))
      if (nf90_get_var(ncid, vid, vals) /= nf90_noerr) call endrun('scam_column_mod: cannot read '//trim(name))
      if (nf90_get_att(ncid, vid, 'units', units) /= nf90_noerr) units = ' '
      if (is_radians(units)) vals = vals*180._r8/pi
      ok = .true.
   end subroutine coord_nc

   subroutine find_column_nc(ncid, dimnames, target_lat, target_lon, close_lat, close_lon, &
        lat_idx, lon_idx, found, lat_dimname)
      integer,                    intent(in)  :: ncid         ! netCDF file id
      character(len=*),           intent(in)  :: dimnames(:)  ! horizontal dims of the field
      real(r8),                   intent(in)  :: target_lat, target_lon
      real(r8),         optional, intent(out) :: close_lat, close_lon
      integer,                    intent(out) :: lat_idx, lon_idx
      logical,          optional, intent(out) :: found
      character(len=*), optional, intent(out) :: lat_dimname
      real(r8), allocatable  :: lats(:), lons(:)
      real(r8)               :: clat, clon
      logical                :: ok, ok2
      character(len=namelen) :: latname, lonname, latdim, londim
      call coord_names(dimnames, latname, lonname)
      call coord_nc(ncid, latname, lats, latdim, ok)
      call coord_nc(ncid, lonname, lons, londim, ok2)
      ok = ok .and. ok2
      if (ok) call search(dimnames, lats, lons, latdim, londim, target_lat, target_lon, &
           clat, clon, lat_idx, lon_idx, ok)
      if (ok .and. present(close_lat)) close_lat = clat
      if (ok .and. present(close_lon)) close_lon = clon
      if (present(lat_dimname)) lat_dimname = latdim
      call finish(ok, found, dimnames)
   end subroutine find_column_nc

   subroutine horiz_dims_nc(ncid, varname, dimnames, ndims, found)
      ! the dimensions of varname that carry a lat or lon coordinate
      use netcdf, only: nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension, &
                        nf90_noerr, nf90_max_var_dims
      integer,           intent(in)  :: ncid
      character(len=*),  intent(in)  :: varname
      character(len=*),  intent(out) :: dimnames(:)
      integer,           intent(out) :: ndims
      logical, optional, intent(out) :: found
      integer :: vid, nd, k, dimids(nf90_max_var_dims)
      character(len=namelen) :: dname, latname, lonname
      ndims = 0
      if (present(found)) found = .false.
      if (nf90_inq_varid(ncid, varname, vid) /= nf90_noerr) return
      if (nf90_inquire_variable(ncid, vid, ndims=nd, dimids=dimids) /= nf90_noerr) return
      do k = 1, nd
         if (nf90_inquire_dimension(ncid, dimids(k), name=dname) /= nf90_noerr) cycle
         call coord_names((/dname/), latname, lonname)
         if (coord_dim_nc(ncid, latname) == dname .or. coord_dim_nc(ncid, lonname) == dname) then
            ndims = ndims + 1
            if (ndims <= size(dimnames)) dimnames(ndims) = dname
         end if
      end do
      if (present(found)) found = (ndims >= 1 .and. ndims <= size(dimnames))
   end subroutine horiz_dims_nc

   function coord_dim_nc(ncid, name) result(dimname)
      ! the dimension of a 1-D variable, blank if there is none
      use netcdf, only: nf90_inq_varid, nf90_inquire_variable, nf90_inquire_dimension, &
                        nf90_noerr, nf90_max_var_dims
      integer,          intent(in) :: ncid
      character(len=*), intent(in) :: name
      character(len=namelen)       :: dimname
      integer :: vid, nd, st, dimids(nf90_max_var_dims)
      dimname = ' '
      if (nf90_inq_varid(ncid, name, vid) /= nf90_noerr) return
      if (nf90_inquire_variable(ncid, vid, ndims=nd, dimids=dimids) /= nf90_noerr) return
      if (nd == 1) st = nf90_inquire_dimension(ncid, dimids(1), name=dimname)
   end function coord_dim_nc

   !============================================================================
   ! PIO
   !============================================================================
   subroutine coord_pio(file, name, vals, dimname, ok)
      use pio, only: file_desc_t, pio_inq_varid, pio_inquire_variable, pio_inquire_dimension, &
                     pio_get_var, pio_get_att, pio_noerr, pio_seterrorhandling, PIO_BCAST_ERROR
      type(file_desc_t),     intent(inout) :: file
      character(len=*),      intent(in)    :: name
      real(r8), allocatable, intent(out)   :: vals(:)
      character(len=*),      intent(out)   :: dimname
      logical,               intent(out)   :: ok
      integer :: vid, nd, n, st, err_handling, dimids(1)
      character(len=namelen) :: units
      ok = .false.
      dimname = ' '
      call pio_seterrorhandling(file, PIO_BCAST_ERROR, err_handling)
      st = pio_inq_varid(file, name, vid)
      if (st == pio_noerr) st = pio_inquire_variable(file, vid, ndims=nd)
      if (st == pio_noerr .and. nd == 1) then
         st = pio_inquire_variable(file, vid, dimids=dimids)
         st = pio_inquire_dimension(file, dimids(1), name=dimname, len=n)
         allocate(vals(n), stat=st)
         if (st /= 0) call endrun('scam_column_mod: cannot allocate vals for '//trim(name))
         if (pio_get_var(file, vid, vals) /= pio_noerr) call endrun('scam_column_mod: cannot read '//trim(name))
         if (pio_get_att(file, vid, 'units', units) /= pio_noerr) units = ' '
         if (is_radians(units)) vals = vals*180._r8/pi
         ok = .true.
      end if
      call pio_seterrorhandling(file, err_handling)
   end subroutine coord_pio

   subroutine find_column_pio(file, dimnames, target_lat, target_lon, close_lat, close_lon, &
        lat_idx, lon_idx, found, lat_dimname)
      use pio, only: file_desc_t
      type(file_desc_t),          intent(inout) :: file
      character(len=*),           intent(in)    :: dimnames(:)
      real(r8),                   intent(in)    :: target_lat, target_lon
      real(r8),         optional, intent(out)   :: close_lat, close_lon
      integer,                    intent(out)   :: lat_idx, lon_idx
      logical,          optional, intent(out)   :: found
      character(len=*), optional, intent(out)   :: lat_dimname
      real(r8), allocatable  :: lats(:), lons(:)
      real(r8)               :: clat, clon
      logical                :: ok, ok2
      character(len=namelen) :: latname, lonname, latdim, londim
      call coord_names(dimnames, latname, lonname)
      call coord_pio(file, latname, lats, latdim, ok)
      call coord_pio(file, lonname, lons, londim, ok2)
      ok = ok .and. ok2
      if (ok) call search(dimnames, lats, lons, latdim, londim, target_lat, target_lon, &
           clat, clon, lat_idx, lon_idx, ok)
      if (ok .and. present(close_lat)) close_lat = clat
      if (ok .and. present(close_lon)) close_lon = clon
      if (present(lat_dimname)) lat_dimname = latdim
      call finish(ok, found, dimnames)
   end subroutine find_column_pio

end module scam_column_mod
