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

      end module reservoir_geometry_module
