module scol_nearest_mod

!-------------------------------------------------------------------------------
! Nearest point to a target (degrees) on unstructured or lat-lon coordinates.
! No model dependencies (a candidate for CESM_share).
!-------------------------------------------------------------------------------

   use shr_kind_mod,  only: r8 => shr_kind_r8
   use shr_const_mod, only: pi => shr_const_pi

   implicit none
   private

   public :: scol_nearest          ! unstructured: index of the nearest point
   public :: scol_nearest_latlon   ! lat-lon: indices of the nearest latitude and longitude
   public :: scol_distance_deg     ! great-circle distance in degrees

contains

   integer function scol_nearest(lats, lons, tlat, tlon)
      ! great-circle distance (haversine); the first of equal minima wins
      real(r8), intent(in) :: lats(:), lons(:), tlat, tlon
      real(r8) :: d2r, a, amin
      integer  :: i
      d2r = pi/180._r8
      amin = huge(1._r8)
      scol_nearest = 0
      do i = 1, size(lats)
         a = sin(0.5_r8*d2r*(lats(i) - tlat))**2 + &
             cos(d2r*tlat)*cos(d2r*lats(i))*sin(0.5_r8*d2r*(lons(i) - tlon))**2
         if (a < amin) then
            amin = a
            scol_nearest = i
         end if
      end do
   end function scol_nearest

   subroutine scol_nearest_latlon(lats, lons, tlat, tlon, ilat, ilon)
      ! nearest latitude, nearest longitude with wrap-around
      real(r8), intent(in)  :: lats(:), lons(:), tlat, tlon
      integer,  intent(out) :: ilat, ilon
      ilat = minloc(abs(lats - tlat), dim=1)
      ilon = minloc(abs(modulo(lons - tlon + 180._r8, 360._r8) - 180._r8), dim=1)
   end subroutine scol_nearest_latlon

   real(r8) function scol_distance_deg(lat1, lon1, lat2, lon2)
      real(r8), intent(in) :: lat1, lon1, lat2, lon2
      real(r8) :: d2r, a
      d2r = pi/180._r8
      a = sin(0.5_r8*d2r*(lat2-lat1))**2 + &
          cos(d2r*lat1)*cos(d2r*lat2)*sin(0.5_r8*d2r*(lon2-lon1))**2
      scol_distance_deg = 2._r8*asin(min(1._r8, sqrt(a)))/d2r
   end function scol_distance_deg

end module scol_nearest_mod
