      module reservoir_geometry_module

      implicit none
      private

      public :: apply_reservoir_stage_geometry
      public :: apply_reservoir_surface_area

      !! Optional reservoir-specific stage-storage parameters.
      integer, parameter, private :: geom_dp = selected_real_kind(15, 300)

      type, private :: reservoir_stage_geometry
        logical :: configured = .false.
        real(geom_dp) :: a = 0.
        real(geom_dp) :: b = 0.
        real(geom_dp) :: c = 0.
        real :: offset_mm = 0.
      end type reservoir_stage_geometry

      type(reservoir_stage_geometry), allocatable, save, private :: stage_geometry(:)
      logical, save, private :: stage_geometry_loaded = .false.

      public :: is_free_drainage
      public :: free_drainage_hydraulics

      type, private :: free_drainage_geometry
        logical :: configured = .false.
        real :: length_m = 0.
        real :: width_m = 0.
        real :: side_slope = 0.
        real :: bed_slope = 0.
        real :: manning_n = 0.
        real :: bottom_mm = 0.
        real :: wet_hours = 24.
      end type free_drainage_geometry

      type(free_drainage_geometry), allocatable, save, private :: &
        drainage_geometry(:)

      logical, save, private :: drainage_loaded = .false.


      contains

      subroutine read_reservoir_geometry(nres)

      use, intrinsic :: iso_fortran_env, only : iostat_end
      use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

      integer, intent(in) :: nres

      integer :: unit_geo, ios, rid, line_number
      logical :: file_exists
      character(len=512) :: line
      real(geom_dp) :: a, b, c, offset_mm

      if (stage_geometry_loaded) return

      allocate(stage_geometry(nres))

      inquire(file='reservoir_geometry.dat', exist=file_exists)

      if (.not. file_exists) then
        write(*,*) 'reservoir_geometry.dat not found.'
        write(*,*) 'Using original reservoir contact geometry.'
        stage_geometry_loaded = .true.
        return
      end if

      open(newunit=unit_geo, file='reservoir_geometry.dat', &
        status='old', action='read', iostat=ios)

      if (ios /= 0) then
        error stop 'Cannot open reservoir_geometry.dat'
      end if

      line_number = 0

      do

        read(unit_geo, '(A)', iostat=ios) line

        if (ios == iostat_end) exit
        if (ios /= 0) error stop 'Error reading reservoir geometry'

        line_number = line_number + 1
        line = adjustl(line)

        if (len_trim(line) == 0) cycle
        if (line(1:1) == '#') cycle

        rid = 0
        a = 0.
        b = 0.
        c = 0.
        offset_mm = -1.

        read(line, *, iostat=ios) rid, a, b, c, offset_mm

        if (ios /= 0) then
          write(*,*) 'Invalid geometry row:', line_number
          error stop 'Invalid reservoir_geometry.dat'
        end if

        if (rid < 1 .or. rid > nres) then
          error stop 'Invalid reservoir index in geometry file'
        end if

        if (stage_geometry(rid)%configured) then
          error stop 'Duplicate reservoir geometry definition'
        end if

        if (.not. all(ieee_is_finite([a, b, c, offset_mm]))) then
          error stop 'Non-finite reservoir geometry parameters'
        end if

        if (a <= 0. .or. c /= 0. .or. offset_mm < 0.) then
          error stop 'Geometry requires a > 0, c = 0, offset >= 0'
        end if

        stage_geometry(rid)%configured = .true.
        stage_geometry(rid)%a = a
        stage_geometry(rid)%b = b
        stage_geometry(rid)%c = c
        stage_geometry(rid)%offset_mm = real(offset_mm)

        write(*,*) 'Stage-storage geometry loaded for reservoir:', rid
        write(*,*) 'a, b, c = ', a, b, c
        write(*,*) 'Offset [mm] = ', offset_mm

      end do

      close(unit_geo)

      stage_geometry_loaded = .true.

      end subroutine read_reservoir_geometry


      real function stage_storage_depth(v_m3, a, b, c) result(h_m)

      real, intent(in) :: v_m3
      real(geom_dp), intent(in) :: a, b, c
      real(geom_dp) :: discriminant, volume

      h_m = 0.

      if (v_m3 <= 0.) return

      volume = real(v_m3, geom_dp)

      discriminant = b*b + 4._geom_dp*a*(volume-c)

      if (discriminant < 0.) then
        error stop 'Invalid stage-storage discriminant'
      end if

      h_m = real(max(0._geom_dp, &
        (-b + sqrt(discriminant))/(2._geom_dp*a)))

      end function stage_storage_depth


      subroutine apply_reservoir_surface_area(jres, nres, &
        pvol_m3, psa_ha, storage_m3, area_ha)

      integer, intent(in) :: jres, nres

      real, intent(in) :: pvol_m3
      real, intent(in) :: psa_ha
      real, intent(in) :: storage_m3
      real, intent(inout) :: area_ha

      real(geom_dp) :: a, b, c
      real(geom_dp) :: discriminant

      !! Preserve the numerical no-weir configuration.
      if (pvol_m3 <= 0.01 .and. psa_ha <= 1.e-6) return

      !! Load reservoir-specific geometry only once.
      call read_reservoir_geometry(nres)

      !! Retain standard SWAT+ area for unconfigured reservoirs.
      if (.not. stage_geometry(jres)%configured) return

      !! No water surface when the reservoir is empty.
      if (storage_m3 <= 0.) then
        area_ha = 0.
        return
      end if

      a = stage_geometry(jres)%a
      b = stage_geometry(jres)%b
      c = stage_geometry(jres)%c

      !! Surface area derived from dV/dh.
      discriminant = b*b + &
        4._geom_dp*a*(real(storage_m3, geom_dp)-c)

      if (discriminant < 0._geom_dp) then
        error stop 'Invalid reservoir surface area'
      end if

      !! Convert horizontal surface area from m2 to ha.
      area_ha = real(sqrt(discriminant)/10000._geom_dp)

      end subroutine apply_reservoir_surface_area



      subroutine apply_reservoir_stage_geometry(jres, nres, &
        pvol_m3, storage_m3, principal_depth_m, &
        current_depth_m, bottom_depth_mm)

      integer, intent(in) :: jres, nres
      real, intent(in) :: pvol_m3, storage_m3
      real, intent(inout) :: principal_depth_m
      real, intent(inout) :: current_depth_m
      real, intent(inout) :: bottom_depth_mm

      call read_reservoir_geometry(nres)

      if (.not. stage_geometry(jres)%configured) return

      principal_depth_m = stage_storage_depth(pvol_m3, &
        stage_geometry(jres)%a, &
        stage_geometry(jres)%b, &
        stage_geometry(jres)%c)

      current_depth_m = stage_storage_depth(storage_m3, &
        stage_geometry(jres)%a, &
        stage_geometry(jres)%b, &
        stage_geometry(jres)%c)

      bottom_depth_mm = stage_geometry(jres)%offset_mm + &
        1000. * principal_depth_m

      end subroutine apply_reservoir_stage_geometry

      subroutine read_free_drainage_geometry(nres)

        use, intrinsic :: iso_fortran_env, only : iostat_end
        use, intrinsic :: ieee_arithmetic, only : ieee_is_finite

        integer, intent(in) :: nres
        integer :: iu, ios, rid
        logical :: exists
        character(len=512) :: line
        real :: l, b, z, slope, n, bottom, hours

        if (drainage_loaded) return

        allocate(drainage_geometry(nres))

        inquire(file='ditch_free_drainage.dat', exist=exists)

        if (.not. exists) then
          drainage_loaded = .true.
          return
        end if

        open(newunit=iu, file='ditch_free_drainage.dat', &
          status='old', action='read', iostat=ios)

        if (ios /= 0) error stop 'Cannot open free drainage file'

        do

          read(iu, '(A)', iostat=ios) line

          if (ios == iostat_end) exit
          if (ios /= 0) error stop 'Error reading free drainage file'

          line = adjustl(line)

          if (len_trim(line) == 0) cycle
          if (line(1:1) == '#') cycle

          read(line, *, iostat=ios) rid, l, b, z, slope, n, &
            bottom, hours

          if (ios /= 0) error stop 'Invalid free drainage row'

          if (rid < 1 .or. rid > nres) then
            error stop 'Invalid free drainage reservoir ID'
          end if

          if (drainage_geometry(rid)%configured) then
            error stop 'Duplicate free drainage reservoir ID'
          end if

          if (.not. all(ieee_is_finite( &
              [l,b,z,slope,n,bottom,hours]))) then
            error stop 'Non-finite free drainage parameter'
          end if

          if (l <= 0. .or. b <= 0. .or. z < 0. .or. &
              slope <= 0. .or. n <= 0. .or. bottom <= 0. .or. &
              hours <= 0. .or. hours > 24.) then
            error stop 'Invalid free drainage geometry'
          end if

          drainage_geometry(rid)%configured = .true.
          drainage_geometry(rid)%length_m = l
          drainage_geometry(rid)%width_m = b
          drainage_geometry(rid)%side_slope = z
          drainage_geometry(rid)%bed_slope = slope
          drainage_geometry(rid)%manning_n = n
          drainage_geometry(rid)%bottom_mm = bottom
          drainage_geometry(rid)%wet_hours = hours

          write(*,*) 'Free drainage configured for reservoir:', rid

        end do

        close(iu)
        drainage_loaded = .true.

      end subroutine read_free_drainage_geometry


      logical function is_free_drainage(jres,nres) result(active)

        integer, intent(in) :: jres, nres

        call read_free_drainage_geometry(nres)

        active = drainage_geometry(jres)%configured

      end function is_free_drainage


      subroutine free_drainage_hydraulics(jres,nres, &
          available_m3,depth_m,area_ha,surface_mm,bottom_mm,hours)

        integer, intent(in) :: jres,nres
        real, intent(in) :: available_m3

        real, intent(out) :: depth_m,area_ha
        real, intent(out) :: surface_mm,bottom_mm,hours

        real :: q, qtest, lo, hi, h
        real :: a, perimeter, radius
        real :: l, b, z, slope, n
        integer :: iter

        call read_free_drainage_geometry(nres)

        if (.not. drainage_geometry(jres)%configured) then
          error stop 'Reservoir not configured for free drainage'
        end if

        l = drainage_geometry(jres)%length_m
        b = drainage_geometry(jres)%width_m
        z = drainage_geometry(jres)%side_slope
        slope = drainage_geometry(jres)%bed_slope
        n = drainage_geometry(jres)%manning_n

        hours = drainage_geometry(jres)%wet_hours
        bottom_mm = drainage_geometry(jres)%bottom_mm

        depth_m = 0.
        area_ha = 0.
        surface_mm = bottom_mm

        if (available_m3 <= 0.) return

        q = available_m3 / (hours * 3600.)

        !! Solve Manning equation by bisection.
        lo = 0.
        hi = bottom_mm / 1000.

        !! Check maximum in-bank conveyance.
        a = hi * (b + z * hi)
        perimeter = b + 2. * hi * sqrt(1. + z*z)
        radius = a / perimeter

        qtest = a * radius**(2./3.) * sqrt(slope) / n

        if (q > qtest) then
          error stop 'Free drainage: bankfull discharge exceeded'
        end if

        do iter = 1, 60

          h = 0.5 * (lo + hi)

          a = h * (b + z*h)
          perimeter = b + 2.*h*sqrt(1.+z*z)
          radius = a / perimeter

          qtest = a * radius**(2./3.) * sqrt(slope) / n

          if (qtest < q) then
            lo = h
          else
            hi = h
          end if

        end do

        depth_m = 0.5 * (lo + hi)

        !! Horizontal water-surface area, consistent with
        !! existing reservoir seepage-area convention.
        area_ha = l * (b + 2.*z*depth_m) / 10000.

        surface_mm = max(0.,bottom_mm - 1000.*depth_m)

      end subroutine free_drainage_hydraulics


      end module reservoir_geometry_module
