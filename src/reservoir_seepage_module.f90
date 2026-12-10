      module reservoir_seepage_module

      use soil_module, only : soil
      use hru_module, only : hru

      implicit none

      !! Soil-moisture-dependent Horton test parameters.
      !!
      !! gamma = ratio of dry-soil infiltration capacity to the
      !!         equilibrium capacity.
      !! kprime = shape parameter controlling the moisture response.
      real :: horton_gamma = 3.0
      real :: horton_kprime = 4.0
      logical :: horton_parameters_loaded = .false.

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



        !! Reservoir backwater state for mapped receiving HRUs.
        !! Updated during reservoir routing and used during subsequent
        !! HRU soil-water routing.
        real, dimension(:), allocatable, save :: hru_res_water_surface_mm
        real, dimension(:), allocatable, save :: hru_res_bottom_depth_mm

      contains

        subroutine set_reservoir_backwater_level(ihru, &
          water_surface_depth_mm, reservoir_bottom_depth_mm)

        integer, intent(in) :: ihru
        real, intent(in) :: water_surface_depth_mm
        real, intent(in) :: reservoir_bottom_depth_mm
        integer :: nhru

        if (.not. allocated(hru)) return

        nhru = size(hru)

        if (nhru <= 0) return
        if (ihru < 1 .or. ihru > nhru) return

        if (.not. allocated(hru_res_water_surface_mm)) then

          allocate(hru_res_water_surface_mm(nhru))
          allocate(hru_res_bottom_depth_mm(nhru))

          !! Default: no reservoir backwater effect.
          hru_res_water_surface_mm = 0.
          hru_res_bottom_depth_mm = 0.

        end if

        hru_res_water_surface_mm(ihru) = max(0., water_surface_depth_mm)
        hru_res_bottom_depth_mm(ihru) = max(0., reservoir_bottom_depth_mm)

        end subroutine set_reservoir_backwater_level


        real function reservoir_latq_backwater_factor(ihru, ly) result(factor)

        integer, intent(in) :: ihru
        integer, intent(in) :: ly

        real :: layer_top_mm
        real :: layer_bottom_mm
        real :: water_surface_depth_mm
        real :: reservoir_bottom_depth_mm
        real :: contacted_thickness_mm

        factor = 1.

        if (.not. allocated(soil)) return
        if (.not. allocated(hru_res_water_surface_mm)) return
        if (.not. allocated(hru_res_bottom_depth_mm)) return

        if (ihru < 1 .or. ihru > size(soil)) return
        if (ihru > size(hru_res_water_surface_mm)) return
        if (.not. allocated(soil(ihru)%phys)) return
        if (ly < 1 .or. ly > soil(ihru)%nly) return

        water_surface_depth_mm = hru_res_water_surface_mm(ihru)
        reservoir_bottom_depth_mm = hru_res_bottom_depth_mm(ihru)

        !! No wetted reservoir interval -> no backwater effect.
        if (reservoir_bottom_depth_mm <= water_surface_depth_mm) return
        if (reservoir_bottom_depth_mm <= 0.) return

        if (soil(ihru)%phys(ly)%thick <= 0.) return

        layer_bottom_mm = soil(ihru)%phys(ly)%d
        layer_top_mm = layer_bottom_mm - soil(ihru)%phys(ly)%thick

        !! Same vertical overlap definition used for reservoir seepage.
        contacted_thickness_mm = max(0., &
          min(layer_bottom_mm, reservoir_bottom_depth_mm) - &
          max(layer_top_mm, water_surface_depth_mm))

        contacted_thickness_mm = min(contacted_thickness_mm, &
          soil(ihru)%phys(ly)%thick)

        factor = 1. - contacted_thickness_mm / &
          soil(ihru)%phys(ly)%thick

        factor = max(0., min(1., factor))

        end function reservoir_latq_backwater_factor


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


      subroutine read_horton_parameters()

      integer :: ios
      integer :: unit_par
      character(len=256) :: line
      character(len=32) :: parameter_name
      real :: parameter_value

      if (horton_parameters_loaded) return

      unit_par = 987

      open(unit=unit_par, file='seepage_moisture.par', status='old', &
           action='read', iostat=ios)

      if (ios /= 0) then
        write(*,*) 'WARNING: seepage_moisture.par not found.'
        write(*,*) 'Using default values:'
        write(*,*) 'gamma  = ', horton_gamma
        write(*,*) 'kprime = ', horton_kprime
        horton_parameters_loaded = .true.
        return
      end if

      do
        read(unit_par, '(A)', iostat=ios) line
        if (ios /= 0) exit

        line = adjustl(line)

        if (len_trim(line) == 0) cycle
        if (line(1:1) == '#') cycle

        read(line, *, iostat=ios) parameter_name, parameter_value
        if (ios /= 0) cycle

        select case (trim(parameter_name))
        case ('gamma')
          horton_gamma = parameter_value
        case ('kprime')
          horton_kprime = parameter_value
        end select
      end do

      close(unit_par)

      horton_parameters_loaded = .true.

      write(*,*) 'Soil-moisture seepage parameters:'
      write(*,*) 'gamma  = ', horton_gamma
      write(*,*) 'kprime = ', horton_kprime

      end subroutine read_horton_parameters


      real function contacted_soil_saturation(ihru, &
        water_surface_depth_mm, reservoir_bottom_depth_mm) &
        result(effective_saturation)

      integer, intent(in) :: ihru
      real, intent(in) :: water_surface_depth_mm
      real, intent(in) :: reservoir_bottom_depth_mm

      integer :: ly
      real :: layer_top_mm
      real :: layer_bottom_mm
      real :: contacted_thickness_mm
      real :: contacted_fraction
      real :: contacted_storage_mm
      real :: contacted_upper_limit_mm

      effective_saturation = 1.

      if (.not. allocated(soil)) return
      if (.not. allocated(hru)) return
      if (ihru < 1 .or. ihru > size(soil)) return
      if (ihru > size(hru)) return
      if (.not. allocated(soil(ihru)%phys)) return

      if (reservoir_bottom_depth_mm <= water_surface_depth_mm) return

      contacted_storage_mm = 0.
      contacted_upper_limit_mm = 0.

      do ly = 1, soil(ihru)%nly

        if (soil(ihru)%phys(ly)%thick <= 0.) cycle

        layer_bottom_mm = soil(ihru)%phys(ly)%d
        layer_top_mm = layer_bottom_mm - soil(ihru)%phys(ly)%thick

        contacted_thickness_mm = max(0., &
          min(layer_bottom_mm, reservoir_bottom_depth_mm) - &
          max(layer_top_mm, water_surface_depth_mm))

        if (contacted_thickness_mm <= 0.) cycle

        contacted_fraction = contacted_thickness_mm / &
                             soil(ihru)%phys(ly)%thick

        contacted_fraction = max(0., min(1., contacted_fraction))

        contacted_storage_mm = contacted_storage_mm + &
          max(0., soil(ihru)%phys(ly)%st) * contacted_fraction

        contacted_upper_limit_mm = contacted_upper_limit_mm + &
          max(0., soil(ihru)%phys(ly)%ul) * contacted_fraction

      end do

      if (contacted_upper_limit_mm > 1.e-12) then
        effective_saturation = contacted_storage_mm / &
                               contacted_upper_limit_mm
      end if

      effective_saturation = max(0., min(1., effective_saturation))

      end function contacted_soil_saturation


      real function soil_moisture_seepage_factor(effective_saturation) &
        result(seepage_factor)

      real, intent(in) :: effective_saturation

      real :: se
      real :: denominator

      call read_horton_parameters()

      se = max(0., min(1., effective_saturation))
      denominator = 1. - exp(-horton_kprime)

      if (abs(denominator) <= 1.e-12) then
        seepage_factor = 1.
      else
        seepage_factor = 1. + (horton_gamma - 1.) * &
          (exp(-horton_kprime * se) - exp(-horton_kprime)) / &
          denominator
      end if

      seepage_factor = max(1., seepage_factor)

      end function soil_moisture_seepage_factor


      real function store_reservoir_seepage_in_hru(ihru, offered_m3, &
        water_surface_depth_mm, reservoir_bottom_depth_mm) &
        result(accepted_m3)

      integer, intent(in) :: ihru
      real, intent(in) :: offered_m3
      real, intent(in) :: water_surface_depth_mm
      real, intent(in) :: reservoir_bottom_depth_mm

      integer :: ly
      integer :: iter
      integer :: nly

      real :: area_conversion
      real :: offered_mm
      real :: accepted_target_mm
      real :: remaining_mm
      real :: distributed_mm
      real :: weight_sum
      real :: share_mm
      real :: layer_add_mm
      real :: actual_added_mm

      real :: layer_top_mm
      real :: layer_bottom_mm
      real :: contacted_thickness_mm
      real :: contacted_fraction
      real :: layer_capacity_mm
      real :: available_layer_capacity_mm
      real :: dep

      real, dimension(:), allocatable :: contact_mm
      real, dimension(:), allocatable :: capacity_mm
      real, dimension(:), allocatable :: added_mm

      accepted_m3 = 0.

      if (offered_m3 <= 0.) return
      if (.not. allocated(soil)) return
      if (.not. allocated(hru)) return

      if (ihru < 1 .or. ihru > size(soil)) return
      if (ihru > size(hru)) return

      if (.not. allocated(soil(ihru)%phys)) return
      if (hru(ihru)%area_ha <= 0.) return

      if (reservoir_bottom_depth_mm <= water_surface_depth_mm) return

      nly = soil(ihru)%nly

      if (nly <= 0) return

      allocate(contact_mm(nly))
      allocate(capacity_mm(nly))
      allocate(added_mm(nly))

      contact_mm = 0.
      capacity_mm = 0.
      added_mm = 0.

      !! Conversion between soil-water depth and volume:
      !! 1 mm over 1 ha equals 10 m3.
      area_conversion = hru(ihru)%area_ha * 10.
      offered_mm = offered_m3 / area_conversion

      !! ------------------------------------------------------------------
      !! Determine the overlap between each soil layer and the wetted
      !! reservoir interval:
      !!
      !!   water_surface_depth_mm to reservoir_bottom_depth_mm
      !!
      !! Soil-layer depths are measured downward from the HRU soil surface.
      !! ------------------------------------------------------------------

      do ly = 1, nly

        if (soil(ihru)%phys(ly)%thick <= 0.) cycle

        layer_bottom_mm = soil(ihru)%phys(ly)%d
        layer_top_mm = layer_bottom_mm - soil(ihru)%phys(ly)%thick

        contacted_thickness_mm = max(0., &
          min(layer_bottom_mm, reservoir_bottom_depth_mm) - &
          max(layer_top_mm, water_surface_depth_mm))

        if (contacted_thickness_mm <= 0.) cycle

        contacted_fraction = contacted_thickness_mm / &
                             soil(ihru)%phys(ly)%thick

        contacted_fraction = max(0., min(1., contacted_fraction))

        layer_capacity_mm = max(0., &
          soil(ihru)%phys(ly)%ul - soil(ihru)%phys(ly)%st)

        !! Only the contacted fraction of the layer storage is available
        !! for direct reservoir seepage.
        capacity_mm(ly) = layer_capacity_mm * contacted_fraction
        contact_mm(ly) = contacted_thickness_mm

      end do

      if (sum(contact_mm) <= 0.) then
        deallocate(contact_mm)
        deallocate(capacity_mm)
        deallocate(added_mm)
        return
      end if

      if (sum(capacity_mm) <= 0.) then
        deallocate(contact_mm)
        deallocate(capacity_mm)
        deallocate(added_mm)
        return
      end if

      accepted_target_mm = min(offered_mm, sum(capacity_mm))
      remaining_mm = accepted_target_mm

      !! ------------------------------------------------------------------
      !! Iteratively distribute water proportional to contacted thickness.
      !!
      !! When a layer reaches capacity, its rejected share is redistributed
      !! among the other contacted layers that still have free capacity.
      !! ------------------------------------------------------------------

      do iter = 1, nly + 2

        if (remaining_mm <= 1.e-10) exit

        weight_sum = 0.

        do ly = 1, nly

          available_layer_capacity_mm = max(0., &
            capacity_mm(ly) - added_mm(ly))

          if (contact_mm(ly) > 0. .and. &
              available_layer_capacity_mm > 1.e-10) then

            weight_sum = weight_sum + contact_mm(ly)

          end if

        end do

        if (weight_sum <= 0.) exit

        distributed_mm = 0.

        do ly = 1, nly

          available_layer_capacity_mm = max(0., &
            capacity_mm(ly) - added_mm(ly))

          if (contact_mm(ly) <= 0.) cycle
          if (available_layer_capacity_mm <= 1.e-10) cycle

          share_mm = remaining_mm * contact_mm(ly) / weight_sum

          layer_add_mm = min(share_mm, &
                             available_layer_capacity_mm)

          layer_add_mm = max(0., layer_add_mm)

          added_mm(ly) = added_mm(ly) + layer_add_mm
          distributed_mm = distributed_mm + layer_add_mm

        end do

        if (distributed_mm <= 1.e-10) exit

        remaining_mm = max(0., remaining_mm - distributed_mm)

      end do

      !! ------------------------------------------------------------------
      !! Write the accepted seepage to the contacted soil layers.
      !! ------------------------------------------------------------------

      actual_added_mm = 0.

      do ly = 1, nly

        if (added_mm(ly) <= 0.) cycle

        soil(ihru)%phys(ly)%st = soil(ihru)%phys(ly)%st + &
                                 added_mm(ly)

        actual_added_mm = actual_added_mm + added_mm(ly)

      end do

      !! Recalculate total profile soil-water storage.
      soil(ihru)%sw = 0.

      do ly = 1, nly
        soil(ihru)%sw = soil(ihru)%sw + soil(ihru)%phys(ly)%st
      end do

      !! Recalculate soil-water storage to 300 mm depth using the existing
      !! SWAT+ convention.
      soil(ihru)%sw_300 = 0.

      do ly = 1, nly

        if (ly == 1) then
          dep = 0.
        else
          dep = soil(ihru)%phys(ly-1)%d
        end if

        if (dep >= 300.) exit

        if (soil(ihru)%phys(ly)%d >= 300.) then

          soil(ihru)%sw_300 = soil(ihru)%sw_300 + &
            soil(ihru)%phys(ly)%st * &
            max(0., 300. - dep) / soil(ihru)%phys(ly)%thick

          exit

        else

          soil(ihru)%sw_300 = soil(ihru)%sw_300 + &
                              soil(ihru)%phys(ly)%st

        end if

      end do

      !! Return the volume actually written to the HRU soil state.
      accepted_m3 = actual_added_mm * area_conversion

      deallocate(contact_mm)
      deallocate(capacity_mm)
      deallocate(added_mm)

      end function store_reservoir_seepage_in_hru

      end module reservoir_seepage_module
