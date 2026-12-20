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





        !! Reservoir backwater state for mapped receiving HRUs.
        !! Updated during reservoir routing and used during subsequent
        !! HRU soil-water routing.
        real, dimension(:), allocatable, save :: hru_res_water_surface_mm
        real, dimension(:), allocatable, save :: hru_res_bottom_depth_mm

        !! Case F: one pre-routing head multiplier per HRU invocation.
        integer, save, private :: bw_profile_hru = 0
        real, save, private :: bw_profile_ratio = 0.

        !! Connectivity-derived directional backwater for unaggregated RUs.
        real, allocatable, save, private :: dev_gen(:), dev_store(:), dev_release(:)
        real, allocatable, save, private :: potential_gen(:), retained_gen(:), ditch_frac(:), bypass_frac(:)
        integer, allocatable, save, private :: hru_res(:), obj_hru(:), obj_res(:)
        real, allocatable, save, private :: elevation_offset_mm(:)
      contains

        subroutine initialize_directional_backwater()
        use hydrograph_module, only: ob, sp_ob, sp_ob1, ru_def, ru_elem
        use reservoir_module, only: res_ob
        use time_module, only: time
        integer :: n, j, k, i, ir, ie, src, dst, e, unit_map, unit_elev
        integer, allocatable :: ref_count(:)
        real(kind=8), allocatable :: ref_sum(:)
        logical, allocatable :: direct(:)
        real :: p, b, f
        n=sp_ob%hru
        allocate(dev_gen(n),dev_store(n),dev_release(n),potential_gen(n),retained_gen(n))
        allocate(ditch_frac(n),bypass_frac(n),hru_res(n),obj_hru(size(ob)),obj_res(size(ob)))
        allocate(elevation_offset_mm(n),direct(n),ref_count(sp_ob%res),ref_sum(sp_ob%res))
        elevation_offset_mm=0.; direct=.false.; ref_count=0; ref_sum=0.d0
        call reset_directional_backwater()
        ditch_frac=0.; bypass_frac=1.; hru_res=0; obj_hru=0; obj_res=0
        if (.not. allocated(res_ob)) return
        do ir=1,sp_ob%res
          do k=1,res_ob(ir)%n_seep_hru
            j=res_ob(ir)%seep_hru(k)%hru_id
            if (j<1.or.j>n) error stop 'Backwater: invalid receiving HRU'
            if (hru_res(j)/=0.and.hru_res(j)/=ir) error stop 'Backwater: overlapping reservoir footprints unsupported'
            hru_res(j)=ir
          end do
        end do
        if (all(hru_res==0)) return
        if (time%step/=0) error stop 'Backwater: only daily routing supported'
        !! Resolve actual HRU membership; RU and HRU IDs need not match.
        do j=1,n
          i=sp_ob1%hru+j-1
          obj_hru(i)=j
          obj_res(i)=hru_res(j)
        end do
        do ir=1,sp_ob%res
          obj_res(sp_ob1%res+ir-1)=ir
        end do
        do i=1,sp_ob%ru
          src=sp_ob1%ru+i-1
          if (ru_def(i)%num_tot/=1) cycle
          ie=ru_def(i)%num(1)
          if (ru_elem(ie)%obtyp/='hru'.or.abs(ru_elem(ie)%frac-1.)>1.e-6) cycle
          j=ru_elem(ie)%obtypno
          obj_hru(src)=j
          obj_res(src)=hru_res(j)
        end do
        open(newunit=unit_map,file='directional_connectivity.txt',status='replace',action='write')
        write(unit_map,'(a)') 'hru reservoir source destination hyd_type fraction ditch_directed'
        do j=1,n
          if (hru_res(j)==0) cycle
          i=sp_ob1%hru+j-1
          if (ob(i)%ru_tot/=1.or.ob(i)%src_tot/=0) error stop 'Backwater: expected one routing unit per receiving HRU'
          src=ob(i)%obj_subs(1)
          if (obj_hru(src)/=j) error stop 'Backwater: aggregated or fractional source RU unsupported'
          if (trim(ob(src)%ruleset)/='null'.and.trim(ob(src)%ruleset)/='0'.and. &
              trim(ob(src)%ruleset)/='') error stop 'Backwater: dynamic connectivity unsupported'
          p=0.; b=0.
          do e=1,ob(src)%src_tot
            if (ob(src)%htyp_out(e)/='tot'.and.ob(src)%htyp_out(e)/='lat') cycle
            dst=ob(src)%obj_out(e)
            if (ob(dst)%typ=='ru'.and.obj_hru(dst)==0) error stop 'Backwater: aggregated destination RU unsupported'
            f=ob(src)%frac_out(e)
            if (f<0..or.f>1.) error stop 'Backwater: invalid routing fraction'
            if (obj_res(dst)==hru_res(j)) then
              p=p+f
              if (ob(dst)%typ=='res'.and.f>0.) direct(j)=.true.
            else
              b=b+f
            end if
            write(unit_map,'(4(i0,1x),a,1x,f12.8,1x,l1)') j,hru_res(j),src,dst, &
              ob(src)%htyp_out(e),f,obj_res(dst)==hru_res(j)
          end do
          if (abs(p+b-1.)>1.e-6) error stop 'Backwater: LATQ routing fractions must sum to one'
          ditch_frac(j)=p; bypass_frac(j)=b
        end do
        close(unit_map)
        !! Unweighted mean elevation of mapped HRUs with direct LATQ to reservoir.
        do j=1,n
          ir=hru_res(j)
          if (ir==0) cycle
          i=sp_ob1%hru+j-1
          if (direct(j)) then
            ref_count(ir)=ref_count(ir)+1
            ref_sum(ir)=ref_sum(ir)+real(ob(i)%elev,kind=8)
          end if
        end do
        open(newunit=unit_elev,file='backwater_elevation_reference.txt',status='replace',action='write')
        write(unit_elev,'(a)') 'hru reservoir direct_reference elevation_m reference_m offset_mm'
        do j=1,n
          ir=hru_res(j)
          if (ir==0) cycle
          if (ref_count(ir)==0) error stop 'Backwater: no directly draining mapped reference HRU'
          i=sp_ob1%hru+j-1
          elevation_offset_mm(j)=real(1000.d0*(real(ob(i)%elev,kind=8)-ref_sum(ir)/ref_count(ir)))
          write(unit_elev,'(2(i0,1x),l1,1x,3(f16.8,1x))') j,ir,direct(j),ob(i)%elev, &
            ref_sum(ir)/ref_count(ir),elevation_offset_mm(j)
        end do
        close(unit_elev)
        end subroutine

        real function reservoir_elevation_offset_mm(j) result(offset)
        integer, intent(in) :: j
        offset=0.
        if (.not.allocated(elevation_offset_mm)) return
        offset=elevation_offset_mm(j)
        end function

        logical function mapped_backwater_hru(j) result(mapped)
        integer, intent(in) :: j
        mapped=.false.
        if (.not.allocated(hru_res)) return
        mapped=hru_res(j)>0
        end function

        subroutine reset_directional_backwater()
        if (allocated(hru_res_water_surface_mm)) hru_res_water_surface_mm=0.
        if (allocated(hru_res_bottom_depth_mm)) hru_res_bottom_depth_mm=0.
        bw_profile_hru=0; bw_profile_ratio=0.
        if (.not.allocated(dev_gen)) return
        dev_gen=0.; dev_store=0.; dev_release=0.
        potential_gen=0.; retained_gen=0.
        end subroutine

        subroutine start_directional_backwater(j)
        integer, intent(in) :: j
        if (.not.allocated(ditch_frac)) return
        if (ditch_frac(j)<=0..or.bypass_frac(j)<=0.) return
        dev_gen(j)=0.; potential_gen(j)=0.; retained_gen(j)=0.
        end subroutine

        subroutine directional_latq(j, factor, q)
        integer, intent(in) :: j
        real, intent(in) :: factor
        real, intent(inout) :: q
        real :: suppressed
        if (.not.allocated(ditch_frac)) return
        if (ditch_frac(j)<=0.) return
        if (bypass_frac(j)>0.) then
          potential_gen(j)=potential_gen(j)+q
          suppressed=ditch_frac(j)*(1.-factor)*q
          retained_gen(j)=retained_gen(j)+suppressed
          dev_gen(j)=dev_gen(j)+bypass_frac(j)*suppressed
          q=q-suppressed
        else
          q=q*factor
        end if
        end subroutine

        subroutine lag_directional_backwater(j, pool, release, generated)
        use time_module, only: time
        integer, intent(in) :: j
        real, intent(in) :: pool, release, generated
        real :: store_before
        integer, save :: unit_diag
        logical, save :: opened=.false.
        if (.not.allocated(ditch_frac)) return
        if (ditch_frac(j)<=0..or.bypass_frac(j)<=0.) return
        store_before=dev_store(j)
        dev_store(j)=max(0.,min(ditch_frac(j)*pool,dev_store(j)+dev_gen(j)))
        dev_release(j)=0.
        if (pool>0.) dev_release(j)=dev_store(j)*max(0.,min(1.,release/pool))
        dev_store(j)=max(0.,dev_store(j)-dev_release(j))
        if (.not.opened) then
          open(newunit=unit_diag,file='directional_latq_diagnostic.txt',status='replace',action='write')
          write(unit_diag,'(a)') 'yr mon day hru potential_mm retained_mm generated_mm dev_gen_mm '// &
            'pool_mm release_mm dev_before_mm dev_release_mm dev_after_mm ditch_release_mm bypass_release_mm'
          opened=.true.
        end if
        write(unit_diag,'(4(i0,1x),11(es18.10,1x))') time%yrc,time%mo,time%day_mo,j, &
          potential_gen(j),retained_gen(j),generated,dev_gen(j),pool,release,store_before, &
          dev_release(j),dev_store(j),ditch_frac(j)*release-dev_release(j), &
          bypass_frac(j)*release+dev_release(j)
        end subroutine

        real function directional_fraction(src,dst,htyp,frac) result(f)
        use hydrograph_module, only: ob
        use hru_module, only: latq
        integer, intent(in) :: src,dst
        character(len=*), intent(in) :: htyp
        real, intent(in) :: frac
        integer :: j
        real :: change
        f=frac
        if (.not.allocated(obj_hru)) return
        if (htyp /= 'tot' .and. htyp /= 'lat') return
        if (ob(src)%typ /= 'ru') return
        j=obj_hru(src)
        if (j<=0) return
        if (ditch_frac(j)<=0..or.bypass_frac(j)<=0.) return
        if (dev_release(j)<=0. .or. latq(j)<=0.) return
        change=dev_release(j)/latq(j)
        if (obj_res(dst)==hru_res(j)) then
          f=frac-change*(frac/ditch_frac(j))
        else
          f=frac+change*(frac/bypass_frac(j))
        end if
        f=max(0.,min(1.,f))
        end function

        subroutine prepare_profile_backwater(ihru, wtdn, profile_sw, depth, ratio, valid)
        integer, intent(in) :: ihru, wtdn
        real, intent(out) :: profile_sw, depth, ratio
        logical, intent(out) :: valid
        integer :: ly
        real :: fc, ul, denom, soil_head, ditch_head, stage

        bw_profile_hru = ihru
        bw_profile_ratio = 0.
        profile_sw = 0.
        depth = -9999.
        ratio = 0.
        valid = .false.
        if (.not. allocated(soil)) return
        if (ihru < 1 .or. ihru > size(soil)) return
        if (.not. allocated(soil(ihru)%phys)) return
        if (soil(ihru)%nly < 2) return
        do ly = 1, soil(ihru)%nly
          profile_sw = profile_sw + soil(ihru)%phys(ly)%st
        end do
        if (wtdn /= 0) return
        fc = soil(ihru)%sumfc
        ul = soil(ihru)%sumul
        denom = max(0.9*ul, 1.1*fc) - fc
        if (profile_sw <= fc .or. denom <= 0. .or. soil(ihru)%zmx <= 0.) return
        depth = soil(ihru)%zmx * (1. - max(0., min(1., (profile_sw-fc)/denom)))
        valid = .true.
        if (.not. allocated(hru_res_water_surface_mm)) return
        if (.not. allocated(hru_res_bottom_depth_mm)) return
        if (ihru > size(hru_res_water_surface_mm) .or. ihru > size(hru_res_bottom_depth_mm)) return
        stage = hru_res_bottom_depth_mm(ihru) - hru_res_water_surface_mm(ihru)
        if (stage <= 0.) return
        !! Both head differences use the same local datum (ditch bottom).
        soil_head = hru_res_bottom_depth_mm(ihru) - depth
        ditch_head = stage
        if (soil_head > ditch_head .and. soil_head > 0.) then
          ratio = max(0., min(1., (soil_head-ditch_head)/soil_head))
        end if
        bw_profile_ratio = ratio
        end subroutine prepare_profile_backwater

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

        hru_res_water_surface_mm(ihru) = water_surface_depth_mm
        hru_res_bottom_depth_mm(ihru) = reservoir_bottom_depth_mm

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

        if (soil(ihru)%phys(ly)%thick <= 0.) return

        layer_bottom_mm = soil(ihru)%phys(ly)%d
        layer_top_mm = layer_bottom_mm - soil(ihru)%phys(ly)%thick

        !! Case F: affected fraction extends below the water surface.
        !! Unresolved or non-positive head gradient falls back to Case E.
        contacted_thickness_mm = max(0., &
          layer_bottom_mm - max(layer_top_mm, water_surface_depth_mm))

        contacted_thickness_mm = min(contacted_thickness_mm, &
          soil(ihru)%phys(ly)%thick)

        factor = 1. - contacted_thickness_mm / soil(ihru)%phys(ly)%thick
        if (bw_profile_hru == ihru) then
          factor = factor + (1.-factor)*bw_profile_ratio
        end if

        factor = max(0., min(1., factor))

        end function reservoir_latq_backwater_factor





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

      use time_module, only: time
      integer, save :: audit_unit
      logical, save :: audit_open=.false.
      real :: full_capacity_mm, full_contact_mm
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

      full_capacity_mm=0.
      full_contact_mm=0.
      do ly=1,nly
        if (contact_mm(ly)>0.) then
          full_capacity_mm=full_capacity_mm+max(0.,soil(ihru)%phys(ly)%ul-soil(ihru)%phys(ly)%st)
          full_contact_mm=full_contact_mm+soil(ihru)%phys(ly)%thick
        end if
      end do
      if (.not.audit_open) then
        open(newunit=audit_unit,file='capacity_audit.txt',status='replace',action='write')
        write(audit_unit,'(a)') 'yr mon day hru offered_m3 overlap_capacity_m3 full_capacity_m3 contact_mm full_thickness_mm'
        audit_open=.true.
      end if
      write(audit_unit,'(4(i0,1x),5(es18.10,1x))') time%yrc,time%mo,time%day_mo,ihru,offered_m3, &
        sum(capacity_mm)*area_conversion,full_capacity_mm*area_conversion,sum(contact_mm),full_contact_mm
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
