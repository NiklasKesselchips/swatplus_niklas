      subroutine res_control (jres)

      use basin_module
      use reservoir_data_module
      use time_module
      use reservoir_module
      use climate_module
      use hydrograph_module
      use conditional_module
      use water_body_module
      use sd_channel_module, only: sd_ch
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      use reservoir_seepage_module, only : &
        store_reservoir_seepage_in_hru, &
        contacted_soil_saturation, &
        soil_moisture_seepage_factor, &
        set_reservoir_backwater_level, reservoir_elevation_offset_mm
      use reservoir_geometry_module, only: &
        apply_reservoir_stage_geometry, &
        apply_reservoir_surface_area, free_drainage_parameters, free_drainage_geometry, &
        free_channel_hydraulics, independent_ditch_chk

      implicit none

      integer :: ii                   !none          |counter
      integer :: jres                 !none          |reservoir number
      integer :: idat                 !              |
      integer :: ihyd                 !none          |counter
      integer :: ised                 !none          |counter
      integer :: irel                 !              |
      integer :: inut                 !none          |counter
      integer :: iob                  !none          |counter
      real :: pvol_m3
      real :: evol_m3
      integer :: ireceiver
      integer :: ihru
      integer, save :: seep_diag_count = 0
      real :: potential_seep_m3
      real :: available_seep_m3
      real :: base_potential_seep_m3
      real :: raw_potential_total_m3
      real :: offer_scale
      real :: remaining_offer_m3
      real :: offered_m3
      real :: accepted_m3
      real :: accepted_total_m3
      real :: total_contact_length_m
      real :: storage_before_seep_m3
      real :: reservoir_loss_m3
      real :: balance_error_m3
      real :: current_area_ha
      real :: seepage_area_ha
      real :: current_water_depth_m
      real :: principal_water_depth_m
      real :: water_surface_depth_mm
      real :: reservoir_bottom_depth_mm
      real :: final_area_ha, final_depth_m, final_bottom_mm, final_surface_mm
      real :: receiver_offset_mm
      logical :: numerical_no_weir, free_drainage_active
      real :: fd_depth_m, fd_area_ha, fd_surface_mm, fd_bottom_mm, fd_hours
      real :: fd_input_bottom_mm, fd_principal_depth, fd_unused_depth
      real(kind=8) :: fd_residual_m3
      integer, save :: fd_mode=0
      logical, save :: fd_loaded=.false.
      logical :: fd_exists
      integer :: fd_cfg,fd_ios
      real, save :: fd_chk=0.
      logical, save :: fd_shared_chk=.false., fd_shared_reported=.false.
      logical, save :: fd_independent_chk=.false., fd_independent_reported=.false.
      character(len=64) :: fd_chk_token
      integer :: fd_ch
      real :: fd_footprint,fd_fraction,fd_start,fd_potential,fd_peak
      real, allocatable, save :: fixed_rain_area_ha(:)
      real :: rain_area_ha, rain_input_area
      integer :: rain_cfg,rain_ios,rain_id
      logical :: rain_exists
      integer, save :: fd_unit
      logical, save :: fd_opened = .false.
      real, dimension(:), allocatable :: offered_by_receiver_m3
      real, dimension(:), allocatable :: accepted_by_receiver_m3
      real, dimension(:), allocatable :: raw_offer_by_receiver_m3
      real, dimension(:), allocatable :: saturation_by_receiver
      real, dimension(:), allocatable :: seep_factor_by_receiver
      real, dimension(:), allocatable :: offset_by_receiver_mm
      integer, save :: seep_route_unit = -1
      logical, save :: seep_route_initialized = .false.

      if (.not. allocated(fixed_rain_area_ha)) then
        allocate(fixed_rain_area_ha(size(res_ob)))
        fixed_rain_area_ha=-1.
        inquire(file='ditch_fixed_rain.dat',exist=rain_exists)
        if (rain_exists) then
          open(newunit=rain_cfg,file='ditch_fixed_rain.dat',status='old',action='read')
          do
            read(rain_cfg,*,iostat=rain_ios) rain_id,rain_input_area
            if (rain_ios<0) exit
            if (rain_ios/=0) error stop 'Invalid fixed ditch rainfall record'
            if (rain_id<1.or.rain_id>size(res_ob)) error stop 'Invalid fixed ditch rainfall ID'
            if (rain_input_area<=0.or.fixed_rain_area_ha(rain_id)>=0) error stop 'Invalid fixed ditch rainfall area'
            fixed_rain_area_ha(rain_id)=rain_input_area
          end do
          close(rain_cfg)
        end if
      end if
      call free_drainage_parameters(jres,ubound(res_ob,1),free_drainage_active,fd_hours,fd_input_bottom_mm)
      if (free_drainage_active) then
        if (.not. fd_loaded) then
          inquire(file='fd_channel_test.dat',exist=fd_exists)
          if (fd_exists) then
            open(newunit=fd_cfg,file='fd_channel_test.dat',status='old',action='read')
            read(fd_cfg,*,iostat=fd_ios) fd_mode,fd_chk_token
            close(fd_cfg)
            if (fd_ios/=0.or.fd_mode<1.or.fd_mode>3) error stop 'Invalid FD channel test'
            fd_shared_chk=(fd_chk_token=='shared_chk')
            fd_independent_chk=(fd_chk_token=='independent_chk')
            if (.not. fd_shared_chk .and. .not. fd_independent_chk) then
              read(fd_chk_token,*,iostat=fd_ios) fd_chk
              if (fd_ios/=0) error stop 'FD conductivity must be numeric, shared_chk or independent_chk'
              if (.not. ieee_is_finite(fd_chk).or.fd_chk<0.) error stop 'Invalid FD conductivity'
            end if
          end if
          fd_loaded=.true.
        end if
        !! Use the effective channel conductivity AFTER SWAT+ applies calibration.
        !! This option requires one common conductivity across all standard channels.
        if (fd_shared_chk) then
          if (.not. allocated(sd_ch)) error stop 'shared_chk requires standard channels'
          if (sp_ob%chandeg<1) error stop 'shared_chk requires at least one standard channel'
          fd_chk=sd_ch(1)%chk
          if (.not. ieee_is_finite(fd_chk).or.fd_chk<0.) error stop 'Invalid shared channel conductivity'
          do fd_ch=1,sp_ob%chandeg
            if (.not. ieee_is_finite(sd_ch(fd_ch)%chk).or.sd_ch(fd_ch)%chk<0.) &
              error stop 'Invalid standard channel conductivity'
            if (abs(sd_ch(fd_ch)%chk-fd_chk)>1.e-6*max(1.,abs(fd_chk))) &
              error stop 'shared_chk requires uniform standard channel conductivity'
          end do
          if (.not. fd_shared_reported) then
            write(*,'(a,g0)') 'FD shared_chk = ',fd_chk
            fd_shared_reported=.true.
          end if
        end if
        !! Independent mode uses the native calibration value, not any standard channel.
        if (fd_independent_chk) then
          fd_chk=independent_ditch_chk
          if (.not. ieee_is_finite(fd_chk).or.fd_chk<0.) &
            error stop 'independent_chk requires global k_ditch absval in calibration.cal'
          if (.not. fd_independent_reported) then
            write(*,'(a,g0)') 'FD independent_chk (k_ditch) = ',fd_chk
            fd_independent_reported=.true.
          end if
        else if (independent_ditch_chk>=0.) then
          error stop 'k_ditch calibration requires independent_chk mode for free drainage'
        end if
        if (time%step /= 0) error stop 'Free drainage requires daily routing'
        if (res_ob(jres)%n_seep_hru <= 0) error stop 'Free drainage requires receiving HRUs'
        if (fd_mode==0.and.res(jres)%flo/=0.) error stop 'Free drainage requires zero initial/carryover storage'
        fd_start=res(jres)%flo
      end if

      iob = res_ob(jres)%ob
      iwst = ob(iob)%wst

      !! adjust precip and temperature for elevation using lapse rates
      w = wst(iwst)%weat
      if (bsn_cc%lapse == 1) call cli_lapse
      wst(iwst)%weat = w

      !! set water body pointer to res
      wbody => res(jres)
      wbody_wb => res_wat_d(jres)

      ht1 = ob(icmd)%hin    !! set incoming flow
      ht2 = resz            !! zero outgoing flow

      !! add incoming flow to reservoir
      res(jres) = res(jres) + ht1

      if (time%yrc > res_hyd(jres)%iyres .or. (time%mo >= res_hyd(jres)%mores   &
                                   .and. time%yrc == res_hyd(jres)%iyres)) then
        !! perform reservoir water/sediment balance
        idat = res_ob(jres)%props
        ihyd = res_dat(idat)%hyd
        ised = res_dat(idat)%sed
        if (.not. free_drainage_active) then
        if(time%step == 0) then
          !! determine reservoir outflow
          irel = res_dat(idat)%release
          d_tbl => dtbl_res(irel)
          pvol_m3 = res_ob(jres)%pvol
          evol_m3 = res_ob(jres)%evol
          call conditions (jres, irel)
          call res_hydro (jres, irel, ihyd, pvol_m3, evol_m3)
          call res_sediment (jres, ihyd, ised)
	    else
	      !call res_hourly
        endif


        end if

      !! calculate water balance for day
      if (free_drainage_active) then
        !! Use the same vertical datum as the impounded configuration.
        fd_principal_depth=0.; fd_unused_depth=0.; fd_bottom_mm=-1.
        call apply_reservoir_stage_geometry(jres,size(res_ob),res_ob(jres)%pvol, &
          0.,fd_principal_depth,fd_unused_depth,fd_bottom_mm)
        if (fd_principal_depth<=0. .or. fd_bottom_mm<=0.) error stop 'Free drainage requires stage geometry'
        if (abs(fd_bottom_mm-fd_input_bottom_mm)>1.) error stop 'Free drainage bottom mismatch (1 mm tolerance)'
        if (fd_mode>0) then
          call free_channel_hydraulics(jres,fd_bottom_mm,ht1%flo,fd_mode==3, &
            fd_depth_m,fd_peak,fd_area_ha,fd_footprint,fd_fraction)
          fd_fraction=min(1.,max(0.,bsn_prm%scoef*fd_fraction))
          fd_hours=1.5
          fd_surface_mm=fd_bottom_mm-1000.*fd_depth_m
          rain_area_ha=fd_footprint
          if (fixed_rain_area_ha(jres)>0.) rain_area_ha=fixed_rain_area_ha(jres)
          res_wat_d(jres)%precip=10.*wst(iwst)%weat%precip*rain_area_ha
          res(jres)%flo=res(jres)%flo+res_wat_d(jres)%precip
          res_wat_d(jres)%seep=max(0.,10.*fd_chk*fd_footprint)
          res_wat_d(jres)%evap=0.
          fd_potential=res_wat_d(jres)%seep
        else
        !! Keep previous prototype rainfall convention for this integration test.
        rain_area_ha=res_ob(jres)%psa
        if (fixed_rain_area_ha(jres)>0.) rain_area_ha=fixed_rain_area_ha(jres)
        res_wat_d(jres)%precip=10.*wst(iwst)%weat%precip*rain_area_ha
        res(jres)%flo=res(jres)%flo+res_wat_d(jres)%precip
        call free_drainage_geometry(jres,fd_bottom_mm,res(jres)%flo,fd_depth_m,fd_area_ha)
        fd_surface_mm=fd_bottom_mm-1000.*fd_depth_m
        res_wat_d(jres)%evap=min(res(jres)%flo,max(0., &
          10.*res_hyd(ihyd)%evrsv*wst(iwst)%weat%pet*fd_area_ha*fd_hours/24.))
        res(jres)%flo=res(jres)%flo-res_wat_d(jres)%evap
        seepage_area_ha=fd_area_ha
        res_wat_d(jres)%seep=max(0.,10.*fd_hours*res_hyd(ihyd)%k*seepage_area_ha)
        end if
      else
      res_wat_d(jres)%evap = 10. * res_hyd(ihyd)%evrsv * wst(iwst)%weat%pet * res_wat_d(jres)%area_ha
      rain_area_ha=res_wat_d(jres)%area_ha
      if (fixed_rain_area_ha(jres)>0.) rain_area_ha=fixed_rain_area_ha(jres)
      res_wat_d(jres)%precip = 10. * wst(iwst)%weat%precip * rain_area_ha

      !! add precip to reservoir storage
      res(jres)%flo = res(jres)%flo + res_wat_d(jres)%precip

      !! subtract outflow from reservoir storage
      res(jres)%flo = res(jres)%flo - ht2%flo
      if (res(jres)%flo < 0.) then
        ht2%flo = ht2%flo + res(jres)%flo
        res(jres)%flo = 0.
      end if

      !! subtract evaporation from reservoir storage
      res(jres)%flo = res(jres)%flo - res_wat_d(jres)%evap
      if (res(jres)%flo < 0.) then
        res_wat_d(jres)%evap = res_wat_d(jres)%evap + res(jres)%flo
        res(jres)%flo = 0.
      end if

      !! Calculate potential seepage using current storage.
      !! Retain original area for unconfigured and no-weir reservoirs.
      seepage_area_ha = res_wat_d(jres)%area_ha

      call apply_reservoir_surface_area(jres, &
        size(res_ob), res_ob(jres)%pvol, &
        res_ob(jres)%psa, res(jres)%flo, &
        seepage_area_ha)

      res_wat_d(jres)%seep = 240. * &
        res_hyd(ihyd)%k * seepage_area_ha

      end if

      !! Route reservoir seepage to mapped HRU soils. Reservoirs without
      !! receiving HRUs retain the standard SWAT+ seepage behavior.
      if (res_ob(jres)%n_seep_hru > 0 .and. .not.(free_drainage_active.and.fd_mode==1)) then

        !! Open routing output once per simulation run.
        if (.not. seep_route_initialized) then
          open(newunit=seep_route_unit, &
            file='reservoir_seepage_routing_day.txt', &
            status='replace', action='write')

          write(seep_route_unit,'(a)') &
            'jday mon day yr res hru contact_m offered_m3 ' // &
            'accepted_m3 potential_m3 available_m3 ' // &
            'accepted_total_m3 storage_before_m3 storage_after_m3 ' // &
              'reservoir_loss_m3 balance_error_m3 ' // &
              'water_surface_depth_mm reservoir_bottom_depth_mm ' // &
              'effective_saturation seepage_factor'

          seep_route_initialized = .true.
        end if

        allocate(offered_by_receiver_m3(res_ob(jres)%n_seep_hru))
        allocate(accepted_by_receiver_m3(res_ob(jres)%n_seep_hru))
        allocate(raw_offer_by_receiver_m3(res_ob(jres)%n_seep_hru))
        allocate(saturation_by_receiver(res_ob(jres)%n_seep_hru))
        allocate(seep_factor_by_receiver(res_ob(jres)%n_seep_hru))
        allocate(offset_by_receiver_mm(res_ob(jres)%n_seep_hru))
        offset_by_receiver_mm=0.

        offered_by_receiver_m3 = 0.
        accepted_by_receiver_m3 = 0.
        raw_offer_by_receiver_m3 = 0.
        saturation_by_receiver = 1.
        seep_factor_by_receiver = 1.

          storage_before_seep_m3 = res(jres)%flo

          !! Original constant-Ks seepage potential, used here as
          !! the equilibrium reference before moisture adjustment.
          base_potential_seep_m3 = max(0., res_wat_d(jres)%seep)

          potential_seep_m3 = 0.
          available_seep_m3 = 0.

          if (free_drainage_active) then
            principal_water_depth_m=fd_principal_depth
            current_water_depth_m=fd_depth_m
            current_area_ha=fd_area_ha
            water_surface_depth_mm=fd_surface_mm
            reservoir_bottom_depth_mm=fd_bottom_mm
            numerical_no_weir=.false.
          else
          !! Derive the effective reservoir water depth and
          !! wetted interval relative to the adjacent HRU surface.
          !! At principal-spillway storage, the water surface is
          !! assumed to be 300 mm below the HRU soil surface.

          principal_water_depth_m = 0.

          if (res_ob(jres)%pvol > 0. .and. &
              res_ob(jres)%psa > 1.e-12) then
            principal_water_depth_m = res_ob(jres)%pvol / &
              (res_ob(jres)%psa * 10000.)
          end if

          reservoir_bottom_depth_mm = 300. + &
            1000. * max(0., principal_water_depth_m)

          current_area_ha = 0.

          if (storage_before_seep_m3 > 0. .and. &
              res_ob(jres)%br1 > 0.) then
            current_area_ha = res_ob(jres)%br1 * &
              storage_before_seep_m3 ** res_ob(jres)%br2
          end if

          !! Geometry-derived surface area.
          call apply_reservoir_surface_area(jres, &
            size(res_ob), res_ob(jres)%pvol, &
            res_ob(jres)%psa, storage_before_seep_m3, &
            current_area_ha)

          current_water_depth_m = 0.

          if (current_area_ha > 1.e-12) then
            current_water_depth_m = storage_before_seep_m3 / &
              (current_area_ha * 10000.)
          end if

          !! Identify the numerical no-weir reservoir.
          numerical_no_weir = &
            res_ob(jres)%pvol <= 0.01 .and. &
            res_ob(jres)%psa <= 1.e-6

          !! Replace the original effective-depth approximation
          !! if a reservoir-specific geometry is configured.
          if (.not. numerical_no_weir) then

            call apply_reservoir_stage_geometry(jres, &
              size(res_ob), res_ob(jres)%pvol, &
              storage_before_seep_m3, principal_water_depth_m, &
              current_water_depth_m, reservoir_bottom_depth_mm)

          end if

          water_surface_depth_mm = reservoir_bottom_depth_mm - &
            1000. * max(0., current_water_depth_m)

          end if

          !! Preserve signed elevations; intersect with layers in the soil routines.
          if (numerical_no_weir) then
            water_surface_depth_mm = max(0., min(reservoir_bottom_depth_mm, water_surface_depth_mm))
          else
            do ireceiver=1,res_ob(jres)%n_seep_hru
              ihru=res_ob(jres)%seep_hru(ireceiver)%hru_id
              offset_by_receiver_mm(ireceiver)=reservoir_elevation_offset_mm(ihru)
            end do
          end if

        total_contact_length_m = 0.
        do ireceiver = 1, res_ob(jres)%n_seep_hru

          ihru = res_ob(jres)%seep_hru(ireceiver)%hru_id

          total_contact_length_m = total_contact_length_m + &
            res_ob(jres)%seep_hru(ireceiver)%contact_length_m
        end do

          accepted_total_m3 = 0.
          raw_potential_total_m3 = 0.
          offer_scale = 0.

          if (total_contact_length_m > 0.) then

            !! First pass: calculate the moisture-dependent
            !! seepage potential for each receiving HRU.
            do ireceiver = 1, res_ob(jres)%n_seep_hru

              ihru = res_ob(jres)%seep_hru(ireceiver)%hru_id

              saturation_by_receiver(ireceiver) = &
                contacted_soil_saturation(ihru, &
                  water_surface_depth_mm + offset_by_receiver_mm(ireceiver), &
                  reservoir_bottom_depth_mm + offset_by_receiver_mm(ireceiver))

              seep_factor_by_receiver(ireceiver) = &
                soil_moisture_seepage_factor( &
                  saturation_by_receiver(ireceiver))

              raw_offer_by_receiver_m3(ireceiver) = &
                base_potential_seep_m3 * &
                res_ob(jres)%seep_hru(ireceiver)%contact_length_m / &
                total_contact_length_m * &
                seep_factor_by_receiver(ireceiver)

              raw_offer_by_receiver_m3(ireceiver) = max(0., &
                raw_offer_by_receiver_m3(ireceiver))

              raw_potential_total_m3 = raw_potential_total_m3 + &
                raw_offer_by_receiver_m3(ireceiver)

            end do

            potential_seep_m3 = raw_potential_total_m3

            available_seep_m3 = min(potential_seep_m3, &
                                    max(0., res(jres)%flo))

            if (potential_seep_m3 > 1.e-12) then
              offer_scale = available_seep_m3 / potential_seep_m3
            end if

            remaining_offer_m3 = available_seep_m3

            !! Second pass: scale the offers to available reservoir
            !! storage and add accepted water to the contacted layers.
            do ireceiver = 1, res_ob(jres)%n_seep_hru

              ihru = res_ob(jres)%seep_hru(ireceiver)%hru_id

              if (ireceiver == res_ob(jres)%n_seep_hru) then
                offered_m3 = remaining_offer_m3
              else
                offered_m3 = raw_offer_by_receiver_m3(ireceiver) * &
                             offer_scale
                offered_m3 = min(offered_m3, remaining_offer_m3)
              end if

              offered_m3 = max(0., offered_m3)
              offered_by_receiver_m3(ireceiver) = offered_m3

              accepted_m3 = store_reservoir_seepage_in_hru( &
                  ihru, offered_m3, water_surface_depth_mm + offset_by_receiver_mm(ireceiver), &
                  reservoir_bottom_depth_mm + offset_by_receiver_mm(ireceiver))

              accepted_by_receiver_m3(ireceiver) = accepted_m3

              if (available_seep_m3 > 1.0 .and. &
                  seep_diag_count < 20) then

                write(*, &
                  '(a,i0,a,i0,a,es16.8,a,es16.8,a,f8.4,a,f8.4)') &
                  "SEEP_HRU res=", jres, &
                  " hru=", ihru, &
                  " offered_m3=", offered_m3, &
                  " accepted_m3=", accepted_m3, &
                  " saturation=", saturation_by_receiver(ireceiver), &
                  " factor=", seep_factor_by_receiver(ireceiver)

              end if

              accepted_total_m3 = accepted_total_m3 + accepted_m3

              remaining_offer_m3 = max(0., &
                remaining_offer_m3 - offered_m3)

            end do

          end if

        !! Remove and report only the volume stored in HRU soils.
        res_wat_d(jres)%seep = accepted_total_m3
        res(jres)%flo = max(0., res(jres)%flo - accepted_total_m3)

        !! Cache the FINAL daily reservoir stage for subsequent HRU routing.
        !! Keep the pre-seepage wetted interval for seepage diagnostics.
        final_area_ha = 0.
        final_depth_m = 0.
        final_bottom_mm = reservoir_bottom_depth_mm
        final_surface_mm = final_bottom_mm
        !! Ignore sub-millilitre numerical residues for the backwater boundary only.
        if (.not. free_drainage_active .and. .not. numerical_no_weir .and. res(jres)%flo > 1.e-6) then
          if (res_ob(jres)%br1 > 0.) then
            final_area_ha = res_ob(jres)%br1 * res(jres)%flo ** res_ob(jres)%br2
          end if
          call apply_reservoir_surface_area(jres, size(res_ob), res_ob(jres)%pvol, &
            res_ob(jres)%psa, res(jres)%flo, final_area_ha)
          if (final_area_ha > 1.e-12) final_depth_m = res(jres)%flo / (final_area_ha * 10000.)
          call apply_reservoir_stage_geometry(jres, size(res_ob), res_ob(jres)%pvol, &
            res(jres)%flo, principal_water_depth_m, final_depth_m, final_bottom_mm)
          final_surface_mm = final_bottom_mm - 1000.*max(0.,final_depth_m)
        end if
        do ireceiver = 1, res_ob(jres)%n_seep_hru
          ihru = res_ob(jres)%seep_hru(ireceiver)%hru_id
          if (numerical_no_weir .or. free_drainage_active) then
            call set_reservoir_backwater_level(ihru, 0., 0.)
          else
            receiver_offset_mm=offset_by_receiver_mm(ireceiver)
            call set_reservoir_backwater_level(ihru, final_surface_mm + receiver_offset_mm, &
              final_bottom_mm + receiver_offset_mm)
          end if
        end do

        !! Mass-balance check for reservoir-to-HRU seepage routing.
        reservoir_loss_m3 = storage_before_seep_m3 - res(jres)%flo
        balance_error_m3 = reservoir_loss_m3 - accepted_total_m3

        do ireceiver = 1, res_ob(jres)%n_seep_hru

          ihru = res_ob(jres)%seep_hru(ireceiver)%hru_id

          write(seep_route_unit, &
            '(6(i0,1x),14(es16.8,1x))') &
            time%day, time%mo, time%day_mo, time%yrc, &
            jres, ihru, &
            res_ob(jres)%seep_hru(ireceiver)%contact_length_m, &
            offered_by_receiver_m3(ireceiver), &
            accepted_by_receiver_m3(ireceiver), &
            potential_seep_m3, &
            available_seep_m3, &
            accepted_total_m3, &
            storage_before_seep_m3, &
            res(jres)%flo, &
            reservoir_loss_m3, &
              balance_error_m3, &
              water_surface_depth_mm + offset_by_receiver_mm(ireceiver), &
              reservoir_bottom_depth_mm + offset_by_receiver_mm(ireceiver), &
              saturation_by_receiver(ireceiver), &
              seep_factor_by_receiver(ireceiver)

        end do

        flush(seep_route_unit)

        deallocate(offered_by_receiver_m3)
        deallocate(accepted_by_receiver_m3)
        deallocate(raw_offer_by_receiver_m3)
        deallocate(saturation_by_receiver)
        deallocate(seep_factor_by_receiver)
        deallocate(offset_by_receiver_mm)

        if (available_seep_m3 > 1.0 .and. seep_diag_count < 20) then
          write(*,'(a,i0,a,es16.8,a,es16.8,a,es16.8,a,es16.8,a,es16.8)') &
            "SEEP_TOTAL res=", jres, &
            " potential_m3=", potential_seep_m3, &
            " available_m3=", available_seep_m3, &
            " accepted_m3=", accepted_total_m3, &
            " storage_before_m3=", storage_before_seep_m3, &
            " storage_after_m3=", res(jres)%flo
          seep_diag_count = seep_diag_count + 1
        end if

      else

        !! Standard SWAT+ seepage loss for an unmapped reservoir.
        res(jres)%flo = res(jres)%flo - res_wat_d(jres)%seep
        if (res(jres)%flo < 0.) then
          res_wat_d(jres)%seep = res_wat_d(jres)%seep + &
                                 res(jres)%flo
          res(jres)%flo = 0.
        end if

      end if

        if (free_drainage_active) then
          !! Release after accepted seepage has been removed and diagnosed.
          if (fd_mode>0) then
            res_wat_d(jres)%evap=min(res(jres)%flo,max(0., &
              10.*bsn_prm%evrch*wst(iwst)%weat%pet*fd_footprint))
            res(jres)%flo=res(jres)%flo-res_wat_d(jres)%evap
            ht2=fd_fraction*res(jres)
            res(jres)=(1.-fd_fraction)*res(jres)
          else
            ht2=res(jres)
            res(jres)=resz
          end if
          fd_residual_m3=real(fd_start,8)+real(ht1%flo,8)+real(res_wat_d(jres)%precip,8)- &
            real(res_wat_d(jres)%evap,8)-real(res_wat_d(jres)%seep,8)-real(ht2%flo,8)-real(res(jres)%flo,8)
          if (.not. fd_opened) then
            open(newunit=fd_unit,file='ditch_free_drainage_day.txt',status='replace',action='write')
            write(fd_unit,'(a)') 'yr mon day res depth_m wet_area_ha wet_hours bottom_mm '// &
              'inflow_m3 precip_m3 evap_m3 accepted_seep_m3 outflow_m3 final_storage_m3 residual_m3 '// &
              'start_storage_m3 footprint_ha base_potential_m3 peak_depth_m rain_area_ha'
            fd_opened=.true.
          end if
          if (fd_mode==0) then
            fd_footprint=0.; fd_potential=0.; fd_peak=fd_depth_m
          end if
          write(fd_unit,'(4(i0,1x),16(es18.10,1x))') time%yrc,time%mo,time%day_mo,jres, &
            fd_depth_m,fd_area_ha,fd_hours,fd_bottom_mm,ht1%flo,res_wat_d(jres)%precip, &
            res_wat_d(jres)%evap,res_wat_d(jres)%seep,ht2%flo,res(jres)%flo,fd_residual_m3, &
            fd_start,fd_footprint,fd_potential,fd_peak,rain_area_ha
        end if

        !! update surface area
        if (res(jres)%flo > 0.) then
          res_wat_d(jres)%area_ha = res_ob(jres)%br1 * res(jres)%flo ** res_ob(jres)%br2
        else
          res_wat_d(jres)%area_ha = 0.
        end if

        !! Update surface area from prescribed geometry.
        call apply_reservoir_surface_area(jres, &
          size(res_ob), res_ob(jres)%pvol, &
          res_ob(jres)%psa, res(jres)%flo, &
          res_wat_d(jres)%area_ha)

        !! Free drainage is a water-quantity-only prototype; no reservoir reactions.
        if (.not. free_drainage_active) then
        !! subtract sediment leaving from reservoir
        res(jres)%sed = res(jres)%sed - ht2%sed
        res(jres)%sil = res(jres)%sil - ht2%sil
        res(jres)%cla = res(jres)%cla - ht2%cla

        !! perform reservoir nutrient balance
        inut = res_dat(idat)%nut
        call res_nutrient (jres, inut, iob)

        !! perform reservoir pesticide transformations
        call res_pest (jres)

        end if

        !! set values for outflow variables
        ob(icmd)%hd(1) = ht2

        if (time%step > 0) then
          do ii = 1, time%step
            ob(icmd)%ts(1,ii) = ht2 / real(time%step)
          end do
        end if

        !! set inflow and outflow variables for reservoir_output
        if (time%yrs > pco%nyskip) then
          res_in_d(jres) = ht1
          res_out_d(jres) = ht2
          !res_in_d(jres)%flo = res_in_d(jres)%flo / 10000.          !m^3 -> ha-m
          !res_out_d(jres)%flo = res_out_d(jres)%flo / 10000.        !m^3 -> ha-m
          !res_wat_d(jres)%evap = res_wat_d(jres)%evap / 10000.      !m^3 -> ha-m
          !res_wat_d(jres)%seep = res_wat_d(jres)%seep / 10000.      !m^3 -> ha-m
          !res_wat_d(jres)%precip = res_wat_d(jres)%precip / 10000.  !m^3 -> ha-m
        end if

      else
        if (free_drainage_active) error stop 'Free-drainage reservoir not active; check construction date'
        !! reservoir has not been constructed yet
        ob(icmd)%hd(1) = ob(icmd)%hin
      end if

      return
      end subroutine res_control
