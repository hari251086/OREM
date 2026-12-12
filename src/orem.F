c     ============================================================
c     orem.F — OREM Driver: Optimal Regularized re-Entry Method
c
c     Full pipeline: TLE → zone selection → RSM → GA → re-entry
c     prediction with iterative A-bound narrowing across zones.
c
c     Author: Harishkumar Sellamuthu
c     ============================================================

      subroutine orem_run(
     &   tle_file, norad_id,
     &   t_obs_cal,
     &   nzones_max, min_zone_pts, max_zone_days,
     &   primary_max_days,
     &   r2_thresh, slope_thresh,
     &   bn_min_init, bn_max_init, n_bn_sweep,
     &   idrag_flag, iadapt_zone, irefine,
     &   ipopsize, maxgen, nbits_e, nbits_a,
     &   pcross, pmute, ga_seed,
     &   ngeo_deg, nsun_deg, nmoon_deg,
     &   WE_rot, EPS_f, FR_rot,
     &   CR_srp, AM_srp, IPSR, ISHAD,
     &   PSR_srp, amuS, amuM,
     &   ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &   reentry_jd, e_opt_out, bn_opt_out, rms_out,
     &   zone_epoch, nzones_used,
     &   zone_status, nzones_valid,
     &   rpe_out, t_mean, t_std,
     &   bn_band, t_band, n_band_valid,
     &   ierr)
c
c     Input
c       tle_file         : TLE file path
c       norad_id         : target NORAD catalog number
c       t_obs_cal(6)     : observed re-entry [yr,mo,dy,hr,mn,sc]
c                          (all zeros = operational mode)
c       primary_max_days : live-prediction PRIMARY recency cap, passed
c                          straight through to zone_select's own
c                          parameter of the same name -- <= 0 disables
c                          it (validation/backfill/manuscript configs
c                          all pass 0.d0, unaffected). Only applies to
c                          the iadapt_zone=0 path (zone_select); issue
c                          #41's zone_select_next path is a diagnostic/
c                          ceiling-study mode already restricted to
c                          known-re-entry runs, never used live, so it
c                          is untouched.
c       iadapt_zone      : issue #41 -- 0=off (default: single
c                          upfront zone_select call, unchanged
c                          behavior), 1=on (RPE-driven sequential zone
c                          selection: zones found one at a time,
c                          band adjusted +/-10 TLE points if |RPE| >
c                          20%). Uses Mode-1 RPE internally, so only
c                          meaningful when t_obs_cal is a real known
c                          re-entry -- a ceiling/diagnostic study, not
c                          usable for an operational (t_obs_cal=0)
c                          prediction. See issue #41.
c       irefine          : issue #40 -- 0=off (default), 1=on: after
c                          the GA converges on a zone's (e, BN) using
c                          the cheap RSM-interpolated fitness, run a
c                          bounded (~25 evaluation) local pattern
c                          search using direct-propagation fitness
c                          (rsm_direct_eval/rsm_refine) instead, since
c                          issue #36 found the interpolated fitness is
c                          systematically ~1.8x more optimistic than
c                          the true, directly-propagated RMS at the
c                          same point. Uses only in-zone TLE data (no
c                          future/oracle information, unlike #41), so
c                          usable in a real operational prediction.
c                          2=same refinement, but the boundary check
c                          and next-zone bn_lo/bn_hi carryover use the
c                          GA's pre-refinement optimum instead of the
c                          refined one -- isolates whether irefine=1's
c                          mixed curated-7 result traces to the same
c                          carryover-chain amplification as issue #41.
c       n_bn_sweep       : issue #43 -- BN-sweep dispersion band, only
c                          computed in operational mode (t_obs_cal all
c                          zero) for the latest zone with a valid
c                          prediction. 0/1=off, >=2=sweep that many
c                          points across the zone's own G3-narrowed
c                          bn_lo_zone/bn_hi_zone window (real space
c                          weather unchanged between points -- see
c                          bn_dispersion.F header for the ISRO
c                          monograph precedent this reuses).
c       zone selection params, area bounds, mass, Cd, GA params,
c       force model params, atmosphere tables
c
c     Output
c       reentry_jd(nzones_max) : predicted re-entry JD per zone
c       e_opt_out(nzones_max)  : optimal eccentricity per zone
c       bn_opt_out(nzones_max) : optimal ballistic number per zone
c       rms_out(nzones_max)    : GA RMS per zone
c       zone_epoch(nzones_max) : zone start epoch (JD)
c       nzones_used            : number of zones processed
c       zone_status(nzones_max): per-zone diagnostic (issue #12):
c                                0=ok, 1=skip_propfail, 2=boundary,
c                                3=nobound, 4=skip_toofewpts. Purely
c                                diagnostic -- does not change
c                                reentry_jd/e_opt_out/bn_opt_out/rpe_out,
c                                except propfail/toofewpts already
c                                skipped a zone before this existed.
c                                If more than one condition fires for a
c                                zone, whichever check runs last wins
c                                (toofewpts, then propfail, then
c                                nobound, then boundary).
c       nzones_valid            : count of zones with zone_status==0
c       rpe_out(nzones_max)    : RPE per zone (%)
c       t_mean, t_std          : mean/std re-entry prediction
c       bn_band(NSWMAX), t_band(NSWMAX) : issue #43 dispersion band --
c                                BN value and resulting re-entry JD
c                                for each sweep point that re-entered
c                                within cap, for the latest zone with
c                                a valid prediction (0 in unused
c                                slots, and always 0 unless operational
c                                mode + n_bn_sweep>=2 + at least one
c                                zone succeeded)
c       n_band_valid           : how many of n_bn_sweep points
c                                produced a re-entry within cap
c       ierr                   : 0=ok, 1=TLE error, 2=no zones,
c                                3=no zone re-entered (drag on)
c     ============================================================
      use orem_opts, only: iopt_no_g3_prior
      implicit double precision (a-h, o-z)
      common /xy/ pi, d2r, r2d, amue, AU, R_Earth

      integer NSWMAX
      parameter(NSWMAX = 10)

c     --- Input arguments ---
      character*(*) tle_file
      integer norad_id, nzones_max
      integer min_zone_pts
      double precision max_zone_days, primary_max_days
      double precision r2_thresh, slope_thresh
      double precision t_obs_cal(6)
      double precision bn_min_init, bn_max_init
      integer n_bn_sweep
      integer idrag_flag, iadapt_zone, irefine
      integer ipopsize, maxgen, nbits_e, nbits_a
      double precision pcross, pmute, ga_seed
      integer ngeo_deg, nsun_deg, nmoon_deg
      double precision WE_rot, EPS_f, FR_rot
      double precision CR_srp, AM_srp
      integer IPSR, ISHAD
      double precision PSR_srp, amuS, amuM
      integer ndim_atm
      double precision ALT_atm(ndim_atm)
      double precision DEN_atm(ndim_atm)
      double precision SCH_atm(ndim_atm)

c     --- Output arguments ---
      double precision reentry_jd(nzones_max)
      double precision e_opt_out(nzones_max)
      double precision bn_opt_out(nzones_max)
      double precision rms_out(nzones_max)
      double precision zone_epoch(nzones_max)
      integer nzones_used
      integer zone_status(nzones_max), nzones_valid
      double precision rpe_out(nzones_max)
      double precision t_mean, t_std
      double precision bn_band(NSWMAX), t_band(NSWMAX)
      integer n_band_valid
      integer ierr

c     --- Internal arrays ---
c     maxpts raised 10000->15000: 11550's real TLE history is 11668
c     entries (46 years, 1979-2025) -- the previous bound silently
c     truncated tle_evolve's fill loop (npts .ge. maxpts) rather than
c     erroring, so this would have quietly dropped the newest ~1700+
c     points without any indication.
      parameter(maxpts = 15000, max_surf = 5000)
      parameter(maxtle = 100000)

c     TLE evolution
      double precision epochs(maxpts), a_tle(maxpts)
      double precision e_tle(maxpts), inc_tle(maxpts)
      double precision raan_tle(maxpts), aop_tle(maxpts)
      double precision ha_tle(maxpts), hp_tle(maxpts)
      double precision ls_tle(maxpts)
      integer npts, ierr_tle

c     Issue #10: TLE quality filtering (tle_filter.F)
      integer mask_tle(maxpts)
      integer nfiltered_tle, nremoved_tle, ngaps_tle
      integer i_filt, j_filt

c     Raw TLE for mean anomaly extraction
      character*24 names_raw(maxtle)
      character*5 catid_raw(maxtle)
      integer norad_raw(maxtle)
      integer epoch_yr_raw(maxtle), revnum_raw(maxtle)
      double precision epoch_day_raw(maxtle)
      double precision ndot_raw(maxtle), nddot_raw(maxtle)
      double precision bstar_raw(maxtle)
      double precision ainc_raw(maxtle), raan_raw(maxtle)
      double precision ecc_raw(maxtle), aop_raw(maxtle)
      double precision ama_raw(maxtle), amm_raw(maxtle)
      integer ntle_raw
      save names_raw, catid_raw, norad_raw
      save epoch_yr_raw, epoch_day_raw, revnum_raw
      save ndot_raw, nddot_raw, bstar_raw
      save ainc_raw, raan_raw, ecc_raw
      save aop_raw, ama_raw, amm_raw

c     Zone selection
      integer zone_start(nzones_max), zone_end(nzones_max)
      integer nzones

c     RSM
      double precision surfaces(max_surf, 3, 3)
      double precision e_grid(3), bn_grid(3)
      double precision tobs(500), apobs(500)
      integer nsurf_pts, nobs, ierr_rsm
      save surfaces


c     Zone data
      double precision epz(500), haz(500), ez(500)
      double precision incz(500), raanz(500), aopz(500)
      double precision maz(500), smaz(500)

c     Propagator output for re-entry (1 point/rev, up to 20k rev)
      parameter(max_reentry = 20000)
      double precision traj_jd(max_reentry)
      double precision traj_x(3, max_reentry)
      double precision traj_xd(3, max_reentry)
      integer exit_code_re, idump_re
      save traj_jd, traj_x, traj_xd

c     Force model
      integer n_force(3)

c     Working
      double precision bn_lo, bn_hi, e_mid, de
      double precision bn_val, t_obs_jd, bn_range, bn_center
      double precision a_kep(7), x0(3), xd0(3), cal0(6)
      integer iz, i, nzone, nvalid, nzone1
      double precision smin, smax
      logical bn_at_bound, e_at_bound
      double precision bn_floor_est
      logical bn_floor_ok

c     Issue #31: osculating IC seed for rsm_generate/estimate_bn_floor
c     (only index-1 of smaz/ez/incz/raanz/aopz/maz is ever used as a
c     propagation initial condition -- see tle_find_osc below)
      double precision a_kep_osc1(7)
      logical osc_ok

c     Issue #32 (G3): BSTAR-informed BN search-range prior, per zone
      double precision bn_lo_zone, bn_hi_zone
      logical bn_prior_ok

c     Issue #41: RPE-driven sequential zone selection (adapt mode)
      parameter(n_adapt_max = 10, rpe_adapt_thresh = 20.d0)
      integer nzones_loop, istart_scan
      logical found_zone
      integer zone_end_orig, iadapt_try, zend_best, zstat_best
      double precision rpe_this, rpe_best, horiz_z
      double precision e_opt_best, bn_opt_best
      double precision rms_best, reentry_best
      logical bnb_best
      double precision bnv_best

c     Issue #40: direct-propagation local refinement (refine mode)
c     refine_max_eval starts with 'r' -- would default to DOUBLE
c     PRECISION under this file's implicit typing (a-h,o-z), but
c     max_eval is declared INTEGER in rsm_refine, so this must be
c     explicit (see feedback_fortran_implicit_typing_trap in project
c     memory -- passing a mistyped double where an integer dummy
c     argument is expected corrupts the callee's value, not a compile
c     error).
      integer refine_max_eval
      parameter(refine_max_eval = 25)
      double precision zone_dur_r, e_refined, bn_refined, rms_refined
      integer neval_r
c     irefine=2: isolate-carryover variant -- refine this zone's own
c     reported outputs same as irefine=1, but the boundary check and
c     next-zone bn_lo/bn_hi carryover use the GA's pre-refinement
c     optimum, not the refined one. Tests whether irefine=1's mixed
c     curated-7 result traces to the same carryover-chain amplification
c     as issue #41, or is independent of it.
      double precision e_ga_only, bn_ga_only, e_bound_val, bn_bound_val

      ierr = 0
      nzones_used = 0
      nzones_valid = 0
      t_mean = 0.d0
      t_std = 0.d0
      n_band_valid = 0
      do i = 1, NSWMAX
         bn_band(i) = 0.d0
         t_band(i) = 0.d0
      end do
      do i = 1, nzones_max
         zone_status(i) = 0
      end do

c     ============================================================
c     Step 1: Load TLE evolution
c     ============================================================
      call tle_evolve(tle_file, norad_id, maxpts,
     &   epochs, a_tle, e_tle, inc_tle,
     &   raan_tle, aop_tle,
     &   ha_tle, hp_tle, ls_tle,
     &   npts, ierr_tle)

      if (ierr_tle .ne. 0) then
         ierr = 1
         return
      end if

c     ============================================================
c     Step 1b: TLE quality filtering (issue #10). Tuned params
c     (sigma_ha=4, sigma_e=6, gap_days=30, nwin=20) per
c     tle_filter.F's header comment -- validated against real TLE
c     histories (42928, 35497, 37151) at a ~1.5% false-positive rate.
c     Compacts the 9 parallel evolution arrays in place, dropping
c     flagged points before zone_select ever sees them.
c     ============================================================
      call tle_filter(epochs, ha_tle, e_tle, npts,
     &   4.0d0, 6.0d0, 30.0d0, 20,
     &   mask_tle, nfiltered_tle, nremoved_tle, ngaps_tle)

      if (nremoved_tle .gt. 0) then
         j_filt = 0
         do i_filt = 1, npts
            if (mask_tle(i_filt) .eq. 1) then
               j_filt = j_filt + 1
               epochs(j_filt)   = epochs(i_filt)
               a_tle(j_filt)    = a_tle(i_filt)
               e_tle(j_filt)    = e_tle(i_filt)
               inc_tle(j_filt)  = inc_tle(i_filt)
               raan_tle(j_filt) = raan_tle(i_filt)
               aop_tle(j_filt)  = aop_tle(i_filt)
               ha_tle(j_filt)   = ha_tle(i_filt)
               hp_tle(j_filt)   = hp_tle(i_filt)
               ls_tle(j_filt)   = ls_tle(i_filt)
            end if
         end do
         npts = j_filt
      end if

c     ============================================================
c     Step 2: Read raw TLE for mean anomaly
c     ============================================================
      open(unit=77, file=tle_file, status='old', err=900)
      call read_tle(77, maxtle, names_raw, catid_raw,
     &   norad_raw, epoch_yr_raw, epoch_day_raw,
     &   ndot_raw, nddot_raw, bstar_raw,
     &   ainc_raw, raan_raw, ecc_raw,
     &   aop_raw, ama_raw, amm_raw,
     &   revnum_raw, ntle_raw)
      close(77)

c     ============================================================
c     Step 3: Zone selection
c     ============================================================
      if (iadapt_zone .eq. 0) then
         call zone_select(epochs, ha_tle, npts,
     &      min_zone_pts, max_zone_days, primary_max_days,
     &      r2_thresh, slope_thresh,
     &      nzones_max,
     &      zone_start, zone_end, nzones)

         if (nzones .eq. 0) then
            ierr = 2
            return
         end if
         nzones_loop = nzones
      else
c        Issue #41: incremental, RPE-driven zone selection -- the
c        remaining zones are discovered one at a time inside the main
c        loop below via zone_select_next, instead of all at once
c        here. Zone 1 is found now (unchanged from zone_select's own
c        "first zone" role) since the BN-floor estimate just below
c        needs zone_start(1)/zone_end(1) before the main loop starts.
         istart_scan = 1
         call zone_select_next(epochs, ha_tle, npts, istart_scan,
     &      min_zone_pts, max_zone_days, r2_thresh, slope_thresh,
     &      zone_start(1), zone_end(1), found_zone)
         if (.not. found_zone) then
            ierr = 2
            return
         end if
         nzones = 1
         nzones_loop = nzones_max
      end if

c     ============================================================
c     Step 4: Convert observed re-entry to JD (if provided)
c     ============================================================
      t_obs_jd = 0.d0
      if (t_obs_cal(1) .gt. 1900.d0) then
         call cal2jd(t_obs_cal, t_obs_jd)
      end if

c     ============================================================
c     Step 5: Zone-by-zone RSM → GA → re-entry prediction
c     Fitness = RMS(predicted_apogee - observed_apogee) over all TLE
c     points in the zone. Matches original genpoen1.f algorithm.
c     ============================================================
      bn_lo = bn_min_init
      bn_hi = bn_max_init
      n_force(1) = 1
      n_force(2) = 1
      n_force(3) = 1
      nvalid = 0

c     Issue #12 (G2): physics-based BN floor from zone 1's own TLE
c     decay rate. Floor-only safety net -- can only extend bn_lo
c     downward from bn_min_init, never touches bn_hi, never raises
c     the floor. Targets objects like 39615 whose true BN falls
c     entirely below the hardcoded default floor.
      nzone1 = zone_end(1) - zone_start(1) + 1
c     the zone work arrays hold 500 points (BN floor needs only a trend)
      if (nzone1 .gt. 500) nzone1 = 500
      do i = 1, nzone1
         epz(i)   = epochs(zone_start(1) + i - 1)
         ez(i)    = e_tle(zone_start(1) + i - 1)
         incz(i)  = inc_tle(zone_start(1) + i - 1)
         raanz(i) = raan_tle(zone_start(1) + i - 1)
         aopz(i)  = aop_tle(zone_start(1) + i - 1)
         smaz(i)  = a_tle(zone_start(1) + i - 1)
      end do
      do j = 1, nzone1
         maz(j) = 0.d0
         call tle_find_ma(norad_id, epz(j),
     &        norad_raw, epoch_yr_raw, epoch_day_raw,
     &        ama_raw, ntle_raw, maxtle, maz(j))
      end do

c     Issue #31: estimate_bn_floor's calibration trial propagation
c     seeds from index 1 of smaz/ez/incz/raanz/aopz/maz -- overwrite
c     just that point with a true SGP4-osculating state (falls back to
c     the existing mean-element values if SGP4 fails).
      call tle_find_osc(norad_id, epz(1),
     &   norad_raw, epoch_yr_raw, epoch_day_raw,
     &   ainc_raw, raan_raw, ecc_raw, aop_raw, ama_raw,
     &   amm_raw, bstar_raw, ntle_raw, maxtle,
     &   a_kep_osc1, osc_ok)
      if (osc_ok) then
         smaz(1)  = a_kep_osc1(1)
         ez(1)    = a_kep_osc1(2)
         incz(1)  = a_kep_osc1(3)
         raanz(1) = a_kep_osc1(4)
         aopz(1)  = a_kep_osc1(5)
         maz(1)   = a_kep_osc1(6)
      end if

      call estimate_bn_floor(epz, smaz, ez, incz, raanz, aopz, maz,
     &   nzone1, n_force, ngeo_deg, nsun_deg, nmoon_deg,
     &   WE_rot, EPS_f, FR_rot,
     &   CR_srp, AM_srp, IPSR, ISHAD, PSR_srp, amuS, amuM,
     &   ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &   bn_floor_est, bn_floor_ok)

      if (bn_floor_ok) then
c        Floor-only: can only extend bn_lo downward from whatever the
c        caller passed as bn_min_init. Deliberately no minimum-value
c        clamp here (unlike the narrow/widen step below, which
c        recenters on a real fitted BN) -- that would risk raising a
c        caller-chosen floor, breaking the "never raises the floor"
c        guarantee.
         if (0.5d0*bn_floor_est .lt. bn_lo) then
            bn_lo = 0.5d0*bn_floor_est
            write(*,'(A,F8.2,A,F8.2)')
     &         '  [INFO] G2 BN floor estimate=', bn_floor_est,
     &         ' -> bn_lo=', bn_lo
         end if
      end if

      do iz = 1, nzones_loop
         zone_status(iz) = 0
         bn_at_bound = .false.

         if (iadapt_zone .eq. 1 .and. iz .gt. 1) then
c           Issue #41: find this zone's initial band now that the
c           previous zone (including any RPE-driven adjustment below)
c           has been finalized -- avoids overlap by construction.
c           Scan resumes from zone_end(iz-1)+1 (that slot's FINAL
c           value, post-adjustment, since iz-1's full processing
c           already completed in the prior loop iteration) rather
c           than a separately-tracked scan pointer, which would
c           otherwise need explicit advancing after every exit path
c           (RPE-adjusted, too-few-TLEs skip, etc.) and is easy to
c           forget on one of them.
            istart_scan = zone_end(iz-1) + 1
            call zone_select_next(epochs, ha_tle, npts, istart_scan,
     &         min_zone_pts, max_zone_days, r2_thresh, slope_thresh,
     &         zone_start(iz), zone_end(iz), found_zone)
            if (.not. found_zone) then
               nzones = iz - 1
               goto 65
            end if
            nzones = iz
         end if

         zone_end_orig = zone_end(iz)
         iadapt_try = 0
         rpe_best = 1.d30

 70      continue
c        Extract TLE data within zone. The zone work arrays (and the
c        RSM/GA observation arrays) hold 500 points: a longer zone is
c        cut to its first 500 instead of overflowing them.
         nzone = zone_end(iz) - zone_start(iz) + 1
         if (nzone .gt. 500) then
            write(*,'(A,I2,A,I6,A)') '  [WARN] Z', iz, ': ', nzone,
     &         ' TLEs, using the first 500'
            zone_end(iz) = zone_start(iz) + 499
            nzone = 500
         end if

c        Issue #12: too few TLEs for reliable RSM. This is a fixed
c        RSM-reliability floor (3 TLEs is sufficient), independent of
c        min_zone_pts (a zone_select tuning parameter for detecting a
c        significant decay trend at selection time, not a statement
c        about RSM's own minimum viable input). Normally unreachable
c        since zone_select already enforces min_zone_pts >= 3 in
c        practice, but guarded here for when TLE quality filtering
c        (#10) can shrink a zone after selection.
         if (nzone .lt. 3) then
            zone_status(iz) = 4
            reentry_jd(iz) = 0.d0
            e_opt_out(iz)  = 0.d0
            bn_opt_out(iz) = 0.d0
            rms_out(iz)    = -1.d0
            zone_epoch(iz) = epochs(zone_start(iz))
            write(*,'(A,I2,A,I3,A)')
     &         '  [WARN] Z', iz, ': skip, too few TLEs for '//
     &         'reliable RSM: nzone=', nzone, ' < 3'
            if (iadapt_zone .eq. 1 .and. iadapt_try .gt. 0) goto 82
            goto 50
         end if

         do i = 1, nzone
            epz(i)   = epochs(zone_start(iz) + i - 1)
            haz(i)   = ha_tle(zone_start(iz) + i - 1)
            ez(i)    = e_tle(zone_start(iz) + i - 1)
            incz(i)  = inc_tle(zone_start(iz) + i - 1)
            raanz(i) = raan_tle(zone_start(iz) + i - 1)
            aopz(i)  = aop_tle(zone_start(iz) + i - 1)
            smaz(i)  = a_tle(zone_start(iz) + i - 1)
         end do

c        Issue #31's noise-matched-apobs bias correction (smooth
c        linfit-trend mean/osculating adjustment to haz) was tried
c        here and REVERTED (issue #34, re-tested 2026-07-27 under the
c        current stack): it now regresses BOTH the latest-zone and
c        ensemble RPE metrics on the curated-7 campaign (mean
c        |latest-zone| 32.1%->25.9%, mean|ensemble| 4.1%->1.9% when
c        removed), the opposite of the small net-positive result that
c        justified keeping it back when it was first revisited
c        (2026-07-25, before max_zone_days=20/the BN-carryover anchor
c        fix/the median ensemble metric existed). Root cause is the
c        same BN-carryover-chain amplification documented elsewhere in
c        this file (see the trust-gated carryover comment below): the
c        correction shifts early-zone BN slightly, which cascades
c        through the carryover chain to different final-zone BN
c        values. haz(i) is left as the smooth mean-element ha_tle
c        trend from the copy loop above, unmodified.

         do j = 1, nzone
            maz(j) = 0.d0
            call tle_find_ma(norad_id, epz(j),
     &           norad_raw, epoch_yr_raw, epoch_day_raw,
     &           ama_raw, ntle_raw, maxtle, maz(j))
         end do

c        Issue #31: rsm_generate's propagation initial condition
c        seeds from index 1 of smaz/ez/incz/raanz/aopz/maz -- overwrite
c        just that point with a true SGP4-osculating state (falls back
c        to the existing mean-element values if SGP4 fails).
c        (Zone-to-zone trajectory-continuity seeding was tried here
c        and measurably WORSENED RPE on both the curated 7-object and
c        broader 30-object campaigns -- mean |RPE| 22.9%->27.4% and
c        22.0%->32.9% respectively, with two objects blowing up over
c        100 points. Root cause: chaining lets one zone's own fit
c        uncertainty compound into the next zone's starting geometry,
c        instead of every zone independently re-anchoring to fresh
c        SGP4 data the way this fallback-only version does. Reverted
c        per user direction; see project memory for the full
c        investigation.)
         call tle_find_osc(norad_id, epz(1),
     &      norad_raw, epoch_yr_raw, epoch_day_raw,
     &      ainc_raw, raan_raw, ecc_raw, aop_raw, ama_raw,
     &      amm_raw, bstar_raw, ntle_raw, maxtle,
     &      a_kep_osc1, osc_ok)
         if (osc_ok) then
            smaz(1)  = a_kep_osc1(1)
            ez(1)    = a_kep_osc1(2)
            incz(1)  = a_kep_osc1(3)
            raanz(1) = a_kep_osc1(4)
            aopz(1)  = a_kep_osc1(5)
            maz(1)   = a_kep_osc1(6)
         end if

c        Eccentricity search half-width: center on the zone's own
c        first-TLE eccentricity, sized to that zone's own observed
c        TLE-to-TLE eccentricity scatter (floored at 5e-4). This is
c        the automated descendant of the manual apogee-tolerance
c        method in Sellamuthu's PhD thesis (Ch.5, p.141-142): there,
c        each zone's e-bound was back-derived from a FIXED apogee-
c        altitude tolerance (+/-3.5 km) via apogee=a(1+e), not chosen
c        directly in eccentricity space -- e.g. Table 5.4's Case (ii)
c        Zone 1 bound [0.6292873,0.6296835] is a +/-3.5km apogee
c        window on object 35497, the same object/bound later hand-
c        typed into the pre-OREM GA config (COSPAR ASR gene9.txt).
c        Why apogee, not perigee, is the well-constrained quantity to
c        bound: Fruh & Schildknecht (2012, J. Guidance Control Dyn.
c        35(5), 1483-1491, DOI 10.2514/1.55843), comparing TLEs
c        against independent optical tracking, found "HEO objects are
c        observed mainly in apogee, which may result[s] in orbits
c        which are not well defined in perigee" (p.1484) -- ground-
c        station tracking opportunity concentrates near apogee (slower
c        angular motion there per Kepler's 2nd law), so a TLE's own
c        fitted eccentricity inherits tight apogee-side precision and
c        loose perigee-side precision. This independently corroborates
c        the same thesis finding (Ch.5, p.139) that mean APOGEE
c        altitude evolves smoothly while mean PERIGEE is erratic --
c        the reason this whole pipeline fits apogee, not perigee, as
c        its primary decay signal (zone_select.F, rsm.F).
         e_mid = ez(1)
         de = 0.d0
         do i = 1, nzone
            if (ez(i) .gt. e_mid + de) de = ez(i) - e_mid
            if (ez(i) .lt. e_mid - de) de = e_mid - ez(i)
         end do
         if (de .lt. 1.d-5) de = 5.d-4

c        Issue #32 (G3): narrow this zone's BN search range using its
c        own TLE-published BSTAR as an informative prior (intersection
c        only -- never widens beyond bn_lo/bn_hi). Falls back to the
c        unmodified bn_lo/bn_hi if this zone's BSTAR is unavailable or
c        the prior window doesn't overlap the caller's range at all.
         if (iopt_no_g3_prior .eq. 0) then
            call estimate_bn_bstar_prior(norad_id, epz, nzone,
     &         norad_raw, epoch_yr_raw, epoch_day_raw, bstar_raw,
     &         ntle_raw, maxtle,
     &         bn_lo, bn_hi, bn_lo_zone, bn_hi_zone, bn_prior_ok)
         else
c           Issue #45 (A10 variant): prior switched off (orem_opts);
c           same result as the prior's own fallback -- carried window.
            bn_lo_zone = bn_lo
            bn_hi_zone = bn_hi
            bn_prior_ok = .false.
         end if
         if (bn_prior_ok) then
            write(*,'(A,I2,A,F7.2,A,F7.2,A)')
     &         '  [INFO] Z', iz, ': G3 BSTAR prior narrows BN to [',
     &         bn_lo_zone, ',', bn_hi_zone, ']'
         end if

         call rsm_generate(
     &      epz, haz, ez, incz, raanz, aopz, maz, smaz,
     &      nzone,
     &      e_mid - de, e_mid + de,
     &      bn_lo_zone, bn_hi_zone,
     &      200, 360, 1.d-10,
     &      n_force, ngeo_deg, nsun_deg, nmoon_deg,
     &      WE_rot, EPS_f, FR_rot,
     &      CR_srp, AM_srp, IPSR, ISHAD,
     &      PSR_srp, amuS, amuM,
     &      ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &      surfaces, nsurf_pts,
     &      tobs, apobs, nobs,
     &      e_grid, bn_grid,
     &      ierr_rsm)

         if (ierr_rsm .ne. 0 .or. nsurf_pts .le. 0) then
            zone_status(iz) = 1
            reentry_jd(iz) = 0.d0
            e_opt_out(iz)  = 0.d0
            bn_opt_out(iz) = 0.d0
            rms_out(iz)    = -1.d0
            zone_epoch(iz) = epz(1)
            write(*,'(A,I2,A)')
     &         '  [WARN] Z', iz, ': skip, RSM/propagator failure '//
     &         '(propagate_ks diverged on more than 6 of 9 grid '//
     &         'points)'
            if (iadapt_zone .eq. 1 .and. iadapt_try .gt. 0) goto 82
            goto 50
         end if

c        Issue #12: does the RSM envelope bound the observations?
c        surfaces(i,ie,ia) is already interpolated at the same times
c        as apobs(i) (rsm_generate builds it that way), so this is a
c        direct per-observation min/max check, no interpolation needed.
c        Warn once per zone (with a count) rather than per point --
c        real zones can have dozens of observations, and one line per
c        violation would flood the console. Warn only -- still runs
c        GA on the existing surfaces.
         nobound_cnt = 0
         do i = 1, nobs
c           failed grid points are NaN (rsm_generate) and are skipped
            smin = 1.d30
            smax = -1.d30
            do ie2 = 1, 3
               do ia2 = 1, 3
                  sv = surfaces(i,ie2,ia2)
                  if (sv .eq. sv) then
                     if (sv .lt. smin) smin = sv
                     if (sv .gt. smax) smax = sv
                  end if
               end do
            end do
            if (smin .le. smax .and.
     &          (apobs(i) .lt. smin .or. apobs(i) .gt. smax))
     &         nobound_cnt = nobound_cnt + 1
         end do
         if (nobound_cnt .gt. 0) then
            zone_status(iz) = 3
            write(*,'(A,I2,A,I3,A,I3,A)')
     &         '  [WARN] Z', iz, ': RSM envelope does not bound ',
     &         nobound_cnt, ' of ', nobs,
     &         ' observations -- proceeding anyway'
         end if

c        GA optimization: match predicted apogee trajectory to TLE observations
         call ga_optimize(
     &      surfaces, max_surf, e_grid, bn_grid,
     &      3, 3, nsurf_pts,
     &      tobs, apobs, nobs,
     &      e_grid(1), e_grid(3),
     &      bn_grid(1), bn_grid(3),
     &      ipopsize, maxgen, nbits_e, nbits_a,
     &      pcross, pmute, ga_seed,
     &      e_opt_out(iz), bn_opt_out(iz), rms_out(iz))

         e_ga_only = e_opt_out(iz)
         bn_ga_only = bn_opt_out(iz)

         if (irefine .eq. 1 .or. irefine .eq. 2) then
c           Issue #40: bounded local refinement using direct-
c           propagation fitness instead of the GA's interpolated
c           fitness. e_grid/bn_grid are the same bounds ga_optimize
c           just searched (set by rsm_generate above).
            zone_dur_r = epz(nzone) - epz(1)
            call rsm_refine(
     &         smaz(1), ez(1), incz(1), raanz(1), aopz(1), maz(1),
     &         epz(1), zone_dur_r,
     &         e_opt_out(iz), bn_opt_out(iz),
     &         e_grid(1), e_grid(3), bn_grid(1), bn_grid(3),
     &         tobs, apobs, nobs,
     &         360, 1.d-10,
     &         n_force, ngeo_deg, nsun_deg, nmoon_deg,
     &         WE_rot, EPS_f, FR_rot,
     &         CR_srp, AM_srp, IPSR, ISHAD,
     &         PSR_srp, amuS, amuM,
     &         ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &         refine_max_eval,
     &         e_refined, bn_refined, rms_refined, neval_r)
            if (neval_r .gt. 0) then
               write(*,'(A,I2,A,F9.6,A,F7.2,A,F9.6,A,F7.2,A,I3)')
     &            '  [REFINE] Z', iz, ': e=', e_opt_out(iz),
     &            ' bn=', bn_opt_out(iz), '  =>  e=', e_refined,
     &            ' bn=', bn_refined, '  nevals=', neval_r
               e_opt_out(iz)  = e_refined
               bn_opt_out(iz) = bn_refined
               rms_out(iz)    = rms_refined
            end if
         end if

c        Issue #12: GA boundary solution (optimum within 15% of a
c        search bound suggests the true value may lie outside the
c        search range). 15% (not a tighter %) because the
c        trajectory-matching RMS fitness (RMS over all TLE points in
c        the zone, not just endpoint magnitude) does not produce a
c        purely monotonic response to BN within a narrow, badly-off
c        window -- empirically, a GA run whose true optimum is well
c        outside a 5 kg/m2 window still lands ~10-12% of the window
c        width from the edge, not exactly on it. Doesn't change this
c        zone's outputs -- only flags it and, for BN specifically,
c        widens (instead of narrows) the next zone's search range
c        below.
         if (irefine .eq. 2) then
            e_bound_val = e_ga_only
            bn_bound_val = bn_ga_only
         else
            e_bound_val = e_opt_out(iz)
            bn_bound_val = bn_opt_out(iz)
         end if
         e_at_bound =
     &      dabs(e_bound_val-e_grid(1)) .le.
     &         0.15d0*(e_grid(3)-e_grid(1)) .or.
     &      dabs(e_bound_val-e_grid(3)) .le.
     &         0.15d0*(e_grid(3)-e_grid(1))
         bn_at_bound =
     &      dabs(bn_bound_val-bn_grid(1)) .le.
     &         0.15d0*(bn_grid(3)-bn_grid(1)) .or.
     &      dabs(bn_bound_val-bn_grid(3)) .le.
     &         0.15d0*(bn_grid(3)-bn_grid(1))
         if (e_at_bound .or. bn_at_bound) then
            zone_status(iz) = 2
            write(*,'(A,I2,A)')
     &         '  [WARN] Z', iz, ': GA optimum at search boundary '//
     &         '-- true value may lie outside the search range'
         end if

c        Re-entry propagation with optimal (e, BN)
         a_kep(1) = smaz(1)
         a_kep(2) = e_opt_out(iz)
         a_kep(3) = incz(1)
         a_kep(4) = raanz(1)
         a_kep(5) = aopz(1)
         a_kep(6) = maz(1)
         a_kep(7) = 0.d0

         rp = smaz(1) * (1.d0 - ez(1))
         a_kep(1) = rp / (1.d0 - e_opt_out(iz))

         call oe2car(a_kep, x0, xd0, 1.d-12)
         call jd2cal(epz(1), cal0)

         bn_val = bn_opt_out(iz)
         zone_epoch(iz) = epz(1)

         if (idrag_flag .eq. 0) then
            reentry_jd(iz) = 0.d0
            exit_code_re   = 0
            idump_re       = 0
            write(*,'(A,I2,A,F8.2)')
     &         '  Z', iz, ': skip re-entry (IDRAG=0) BN=', bn_val
         else
            period_s = 2.d0*pi*dsqrt(a_kep(1)**3/amue)
            period_d = period_s / 86400.d0
            nrev_re = int(5.d0*365.25d0 / period_d) + 1
            if (nrev_re .gt. max_reentry-1) nrev_re = max_reentry-1

            idump_re = 1
            call propagate_ks(
     &         x0, xd0, cal0,
     &         nrev_re, 360, 1.d-10,
     &         n_force, ngeo_deg, nsun_deg, nmoon_deg,
     &         bn_val, idrag_flag, WE_rot, EPS_f, FR_rot,
     &         CR_srp, AM_srp, IPSR, ISHAD,
     &         PSR_srp, amuS, amuM,
     &         ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &         max_reentry, idump_re,
     &         traj_jd, traj_x, traj_xd,
     &         exit_code_re)

            write(*,'(A,I2,A,I2,A,I6,A,F8.2)')
     &         '  Z', iz, ': exit=', exit_code_re,
     &         ' pts=', idump_re, ' BN=', bn_val

            if (exit_code_re .eq. 1) then
               reentry_jd(iz) = traj_jd(idump_re)
               nvalid = nvalid + 1
            else
               reentry_jd(iz) = 0.d0
            end if
         end if

c        Issue #43: BN-sweep dispersion band, operational mode only
c        (no observed epoch -- with a known t_obs_jd, RPE itself is
c        the honest error measure and a band adds nothing). Overwrite
c        every time a zone succeeds: zones process in order and
c        PRIMARY is defined (report.F) as the LAST zone with a valid
c        prediction, so whatever survives after the loop ends is
c        automatically PRIMARY's band -- same convention already used
c        for reentry_jd(iz)/e_opt_out(iz) themselves, no extra
c        state needed. Sweeps this zone's own G3-narrowed
c        bn_lo_zone/bn_hi_zone window with the same x0/xd0/cal0 and
c        real (unperturbed) space weather the deterministic call just
c        used -- see bn_dispersion.F for the ISRO monograph precedent.
         if (t_obs_jd .le. 0.d0 .and. n_bn_sweep .gt. 1 .and.
     &       reentry_jd(iz) .gt. 0.d0) then
            call bn_dispersion_band(
     &         x0, xd0, cal0, bn_lo_zone, bn_hi_zone, n_bn_sweep,
     &         n_force, ngeo_deg, nsun_deg, nmoon_deg,
     &         idrag_flag, WE_rot, EPS_f, FR_rot,
     &         CR_srp, AM_srp, IPSR, ISHAD,
     &         PSR_srp, amuS, amuM,
     &         ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &         nrev_re, max_reentry,
     &         bn_band, t_band, n_band_valid)
         end if

c        Issue #41: RPE-driven band adjustment (ceiling study, adapt
c        mode only -- needs a known t_obs_jd, so this never runs in
c        operational mode). Same Mode-1 RPE formula as compute_rpe.
c        Greedy: grow zone_end outward first (the known failure mode
c        here is windows too short to extrapolate reliably, see the
c        61734 root-cause note below), then shrink; stop at the first
c        band under threshold, else keep whichever band scored best
c        across all attempts.
         if (iadapt_zone .eq. 1 .and. t_obs_jd .gt. 0.d0 .and.
     &       reentry_jd(iz) .gt. 0.d0) then
            horiz_z = t_obs_jd - epz(1)
            if (dabs(horiz_z) .gt. 0.1d0) then
               rpe_this = (reentry_jd(iz) - t_obs_jd)
     &                  / horiz_z * 100.d0
            else
               rpe_this = 0.d0
            end if

            if (iadapt_try .eq. 0 .or.
     &          dabs(rpe_this) .lt. dabs(rpe_best)) then
               rpe_best     = rpe_this
               zend_best    = zone_end(iz)
               e_opt_best   = e_opt_out(iz)
               bn_opt_best  = bn_opt_out(iz)
               rms_best     = rms_out(iz)
               reentry_best = reentry_jd(iz)
               zstat_best   = zone_status(iz)
               bnb_best     = bn_at_bound
               bnv_best     = bn_bound_val
            end if

            if (dabs(rpe_this) .gt. rpe_adapt_thresh .and.
     &          iadapt_try .lt. n_adapt_max) then
               iadapt_try = iadapt_try + 1
               if (iadapt_try .le. n_adapt_max/2) then
c                 Grow outward first
                  zone_end(iz) = zone_end_orig + iadapt_try
               else
c                 Then shrink (never below min_zone_pts)
                  zone_end(iz) = zone_end_orig
     &               - (iadapt_try - n_adapt_max/2)
                  if (zone_end(iz) - zone_start(iz) + 1 .lt.
     &                min_zone_pts) goto 80
               end if
               if (zone_end(iz) .gt. npts) goto 80
               write(*,'(A,I2,A,F8.1,A,I3,A,I5,A,I5,A)')
     &            '  [ADAPT] Z', iz, ': RPE=', rpe_this,
     &            '% (>20%), retry #', iadapt_try,
     &            ' band=[', zone_start(iz), ',', zone_end(iz), ']'
               goto 70
            end if

 80         continue
            if (dabs(rpe_best) .lt. dabs(rpe_this)) then
               zone_end(iz)    = zend_best
               e_opt_out(iz)   = e_opt_best
               bn_opt_out(iz)  = bn_opt_best
               rms_out(iz)     = rms_best
               reentry_jd(iz)  = reentry_best
               zone_status(iz) = zstat_best
               bn_at_bound     = bnb_best
               bn_bound_val    = bnv_best
            end if
            write(*,'(A,I2,A,F8.1,A,I3,A)')
     &         '  [ADAPT] Z', iz, ': final RPE=', rpe_best,
     &         '% after ', iadapt_try, ' adjustment(s)'
         else if (iadapt_zone .eq. 1 .and. t_obs_jd .gt. 0.d0 .and.
     &            iadapt_try .gt. 0) then
c           this retry gave no re-entry: fall back to the best band
            goto 82
         end if
         goto 84

c        Issue #41 fix (2026-10-12): a retry that was skipped (too few
c        TLEs, RSM failure) or predicted no re-entry used to leave the
c        zone on that failed attempt; return to the best band instead.
 82      continue
         zone_end(iz)    = zend_best
         e_opt_out(iz)   = e_opt_best
         bn_opt_out(iz)  = bn_opt_best
         rms_out(iz)     = rms_best
         reentry_jd(iz)  = reentry_best
         zone_status(iz) = zstat_best
         zone_epoch(iz)  = epochs(zone_start(iz))
         bn_at_bound     = bnb_best
         bn_bound_val    = bnv_best
         write(*,'(A,I2,A,F8.1,A,I3,A)')
     &      '  [ADAPT] Z', iz, ': retry failed, best band kept, RPE=',
     &      rpe_best, '% after ', iadapt_try, ' adjustment(s)'
 84      continue

c        Issue #33 revisit: restore the v1.21 trust-gated BN-range
c        narrow/widen-on-boundary logic (removed in #33 as an
c        isolated experiment; removing it measurably regressed RPE
c        22.9%->26.2%/22.0%->23.2% on its own, but that was tested
c        BEFORE G3 (issue #32) existed). This adjusts the GLOBAL
c        bn_lo/bn_hi carried into the next zone -- composes with G3
c        naturally, since G3 intersects its own per-zone BSTAR prior
c        against whatever bn_lo/bn_hi currently is at call time. Same
c        v1.21 trust gate as before: only chain from a zone whose fit
c        carries real drag signal (drag on: it predicted a re-entry;
c        drag off: zone_status(iz)==0) -- an untrusted zone's BN is
c        weak-signal noise, chaining from it previously imprisoned
c        later zones (37151's 8-zone chain marched [12.5,160] to
c        [17.2,24.9] through seven untrusted zones). Untrusted zones
c        leave the range unchanged for the next zone.
c        Carryover chain sensitivity investigation (2026-07-26): a
c        boundary-pinned zone's own bn_opt is definitionally
c        unreliable -- it sits at whatever edge the CURRENT window
c        happened to have, not necessarily the true value. The
c        original widen-on-boundary logic above still RECENTERED on
c        that unreliable value before widening, which lets a run of
c        boundary hits walk/escalate the window in one direction
c        each time, rather than actually escaping a too-narrow trap.
c        Confirmed directly this session (61734, max_zone_days=20
c        campaign): BN 16.3(bound)->58.6->89.4(bound)->136.0(bound),
c        RPE 25.4%->181.5%, each boundary zone's own value becoming
c        the next zone's new center. Fix: widen around the EXISTING
c        center instead of the boundary-pinned zone's own value --
c        preserves the original "give the next zone more room to
c        escape a too-narrow window" intent without letting the
c        window's center itself drift on an untrustworthy point.
         if ((idrag_flag .eq. 1 .and. reentry_jd(iz) .gt. 0.d0)
     &       .or.
     &       (idrag_flag .eq. 0 .and. zone_status(iz) .eq. 0)) then
            if (bn_at_bound) then
               bn_center = (bn_hi + bn_lo) / 2.d0
               bn_range = (bn_hi - bn_lo) * 1.5d0
               bn_lo = bn_center - bn_range / 2.d0
               bn_hi = bn_center + bn_range / 2.d0
            else
               bn_range = (bn_hi - bn_lo) * 0.5d0
               bn_lo = bn_bound_val - bn_range / 2.d0
               bn_hi = bn_bound_val + bn_range / 2.d0
            end if
            if (bn_lo .lt. 10.d0) bn_lo = 10.d0
         end if

 50      continue
      end do

 65   continue
      nzones_used = nzones

      nzones_valid = 0
      do iz = 1, nzones
         if (zone_status(iz) .eq. 0) nzones_valid = nzones_valid + 1
      end do

c     ============================================================
c     Step 6: Compute RPE
c     ============================================================
      call compute_rpe(reentry_jd, zone_epoch, nzones,
     &   t_obs_jd, rpe_out, t_mean, t_std, nzones_max)

c     "no zone re-entered" is only a failure with drag on
      if (nvalid .eq. 0 .and. idrag_flag .eq. 1) ierr = 3

      return

 900  continue
      ierr = 1
      return
      end

c     ============================================================
      subroutine compute_rpe(reentry_jd, zone_epoch, nzones,
     &   t_obs_jd, rpe, t_mean, t_std, maxz)
c
c     RPE metric — two modes:
c     Mode 1 (t_obs > 0): RPE vs observed re-entry
c     Mode 2 (t_obs = 0): RPE vs ensemble median
c
c     Issue #29 (61734 zone-1 investigation, 2026-07-26): t_mean is the
c     MEDIAN of valid per-zone predictions, not the arithmetic mean --
c     parameter name kept as t_mean since every caller (report.F,
c     campaign scripts, tests) references it positionally, not by name.
c     Root cause for 61734's own 759.7%/181.7% ensemble RPE: zone 1 is a
c     genuinely well-fitted (R2=0.994) 19-day window at ~35,000 km
c     apogee, only 138 days before the object's true re-entry -- a
c     confirmed non-G3 effect (a no-G3 test still lands the fit at a
c     non-boundary BN=26.3 with RPE unchanged at 763.9%): the local
c     decay rate this window measures cannot be linearly extrapolated
c     the ~1000+ days a constant-BN propagation implies, because the
c     real object's decay accelerates far faster than that. The
c     arithmetic mean lets this one early, long-horizon outlier
c     dominate the ensemble; the median does not. Re-verified against
c     the current 50-object campaign (scratch_rpe/
c     ensemble_eval_50obj.py, current codebase state, not the v1.20
c     figures): median beats uniform mean on every aggregate stat
c     (median|RPE| 26.9%->20.1%, mean 49.5%->40.4%) though both remain
c     behind the already-shipped latest-zone PRIMARY estimate
c     (12.4%/36.2%) -- this changes the SECONDARY ensemble indicator
c     only, per report.F's v1.20 "PRIMARY (latest zone) + ensemble
c     spread" structure, not the primary metric itself.
c     ============================================================
      implicit double precision (a-h, o-z)
      integer nzones, maxz
      double precision reentry_jd(maxz), zone_epoch(maxz)
      double precision t_obs_jd
      double precision rpe(maxz), t_mean, t_std

      double precision vals(maxz), vtmp
      integer i, j, nvalid

c     Gather valid predictions
      nvalid = 0
      do i = 1, nzones
         if (reentry_jd(i) .gt. 0.d0) then
            nvalid = nvalid + 1
            vals(nvalid) = reentry_jd(i)
         end if
      end do

      if (nvalid .eq. 0) then
         t_mean = 0.d0
         t_std = 0.d0
         do i = 1, nzones
            rpe(i) = 0.d0
         end do
         return
      end if

c     Insertion sort (nvalid <= nzones_max, always small) then median
      do i = 2, nvalid
         vtmp = vals(i)
         j = i - 1
         do while (j .ge. 1)
            if (vals(j) .le. vtmp) exit
            vals(j+1) = vals(j)
            j = j - 1
         end do
         vals(j+1) = vtmp
      end do

      if (mod(nvalid,2) .eq. 1) then
         t_mean = vals((nvalid+1)/2)
      else
         t_mean = 0.5d0*(vals(nvalid/2) + vals(nvalid/2+1))
      end if

c     Std deviation around the median (same spread semantics as
c     before, just centered on the new estimator)
      t_std = 0.d0
      do i = 1, nvalid
         t_std = t_std + (vals(i) - t_mean)**2
      end do
      if (nvalid .gt. 1) then
         t_std = dsqrt(t_std / dble(nvalid - 1))
      else
         t_std = 0.d0
      end if

c     Compute RPE per zone
      do i = 1, nzones
         if (reentry_jd(i) .le. 0.d0) then
            rpe(i) = 0.d0
         else if (t_obs_jd .gt. 0.d0) then
c           Mode 1: vs observed
            denom = t_obs_jd - zone_epoch(i)
            if (dabs(denom) .gt. 0.1d0) then
               rpe(i) = (reentry_jd(i) - t_obs_jd)
     &                / denom * 100.d0
            else
               rpe(i) = 0.d0
            end if
         else
c           Mode 2: vs ensemble median
            denom = t_mean - zone_epoch(i)
            if (dabs(denom) .gt. 0.1d0) then
               rpe(i) = (reentry_jd(i) - t_mean)
     &                / denom * 100.d0
            else
               rpe(i) = 0.d0
            end if
         end if
      end do

      return
      end

c     ============================================================
      subroutine tle_find_ma(norad_id, epoch_jd,
     &   norad_raw, epoch_yr_raw, epoch_day_raw,
     &   ama_raw, ntle_raw, maxtle, ma_out)
c     Find mean anomaly from raw TLE array matching epoch (nearest
c     record within 0.01 d, see tle_match_idx).
c     ============================================================
      implicit double precision (a-h, o-z)
      integer norad_id, ntle_raw, maxtle
      integer norad_raw(maxtle), epoch_yr_raw(maxtle)
      double precision epoch_day_raw(maxtle)
      double precision ama_raw(maxtle)
      double precision epoch_jd, ma_out

      ma_out = 0.d0
      call tle_match_idx(norad_id, epoch_jd,
     &   norad_raw, epoch_yr_raw, epoch_day_raw,
     &   ntle_raw, maxtle, im)
      if (im .gt. 0) ma_out = ama_raw(im)

      return
      end

c     ============================================================
      subroutine tle_match_idx(norad_id, epoch_jd,
     &   norad_raw, epoch_yr_raw, epoch_day_raw,
     &   ntle_raw, maxtle, imatch)
c     Index of norad_id's raw TLE whose epoch is NEAREST epoch_jd,
c     within 0.01 d (0 if none). tle_evolve keeps TLEs that are only
c     0.001 d (86 s) apart as separate points, so taking the FIRST
c     record within 0.01 d -- as tle_find_ma/osc/bstar did until
c     2026-10-12 -- could return a neighbouring TLE's mean anomaly,
c     osculating state or BSTAR (0.6 % of points over the input
c     files, up to 17 % for some objects).
c     ============================================================
      implicit double precision (a-h, o-z)
      integer norad_id, ntle_raw, maxtle, imatch
      integer norad_raw(maxtle), epoch_yr_raw(maxtle)
      double precision epoch_day_raw(maxtle), epoch_jd
      integer i

      imatch = 0
      dbest = 0.01d0
      do i = 1, ntle_raw
         if (norad_raw(i) .eq. norad_id) then
            call tle_epoch2jd(epoch_yr_raw(i),
     &           epoch_day_raw(i), djd_tmp)
            dd = dabs(djd_tmp - epoch_jd)
            if (dd .lt. dbest) then
               dbest = dd
               imatch = i
               if (dd .eq. 0.d0) return
            end if
         end if
      end do

      return
      end

c     ============================================================
      subroutine tle_find_osc(norad_id, epoch_jd,
     &   norad_raw, epoch_yr_raw, epoch_day_raw,
     &   ainc_raw, raan_raw, ecc_raw, aop_raw, ama_raw,
     &   amm_raw, bstar_raw, ntle_raw, maxtle,
     &   a_kep_osc, ok)
c
c     Issue #31: find the raw TLE matching epoch_jd (same epoch-match
c     tolerance as tle_find_ma) and convert its mean elements to a
c     true osculating 6-element set via SGP4 (tle2sv) + car2oe, for
c     seeding a propagation initial condition that isn't itself
c     mean-element-biased.
c
c     Output
c       a_kep_osc(7) : [a,e,i,RAAN,AOP,MA,EA] -- a in km, angles deg
c       ok           : .true. if a match was found and SGP4 succeeded
c     ============================================================
      implicit double precision (a-h, o-z)
      integer norad_id, ntle_raw, maxtle
      integer norad_raw(maxtle), epoch_yr_raw(maxtle)
      double precision epoch_day_raw(maxtle)
      double precision ainc_raw(maxtle), raan_raw(maxtle)
      double precision ecc_raw(maxtle), aop_raw(maxtle)
      double precision ama_raw(maxtle), amm_raw(maxtle)
      double precision bstar_raw(maxtle)
      double precision epoch_jd, a_kep_osc(7)
      logical ok

      double precision r_osc(3), v_osc(3)
      integer ierr_sv, i

      ok = .false.
      call tle_match_idx(norad_id, epoch_jd,
     &   norad_raw, epoch_yr_raw, epoch_day_raw,
     &   ntle_raw, maxtle, i)
      if (i .eq. 0) return
      call tle2sv(epoch_yr_raw(i), epoch_day_raw(i),
     &   ainc_raw(i), raan_raw(i), ecc_raw(i),
     &   aop_raw(i), ama_raw(i), amm_raw(i),
     &   bstar_raw(i), r_osc, v_osc, ierr_sv)
      if (ierr_sv .eq. 0) then
         call car2oe(r_osc, v_osc, a_kep_osc)
         ok = .true.
      end if

      return
      end

c     ============================================================
      subroutine tle_find_bstar(norad_id, epoch_jd,
     &   norad_raw, epoch_yr_raw, epoch_day_raw, bstar_raw,
     &   ntle_raw, maxtle, bstar_out)
c     Find BSTAR from raw TLE array matching epoch (nearest record
c     within 0.01 d, see tle_match_idx).
c     ============================================================
      implicit double precision (a-h, o-z)
      integer norad_id, ntle_raw, maxtle
      integer norad_raw(maxtle), epoch_yr_raw(maxtle)
      double precision epoch_day_raw(maxtle), bstar_raw(maxtle)
      double precision epoch_jd, bstar_out
      integer i

      bstar_out = 0.d0
      call tle_match_idx(norad_id, epoch_jd,
     &   norad_raw, epoch_yr_raw, epoch_day_raw,
     &   ntle_raw, maxtle, i)
      if (i .gt. 0) bstar_out = bstar_raw(i)

      return
      end

c     ============================================================
      subroutine estimate_bn_bstar_prior(norad_id, epz, nzone,
     &   norad_raw, epoch_yr_raw, epoch_day_raw, bstar_raw,
     &   ntle_raw, maxtle,
     &   bn_lo_in, bn_hi_in, bn_lo_out, bn_hi_out, ok)
c
c     Issue #32 (G3): BSTAR-informed BN search-range prior. Fitted BN
c     anti-correlates with each TLE's own published BSTAR (project
c     memory, Phase 2 finding: median r=-0.70 across 20 objects with
c     >=3 zones) -- expected by construction, since BSTAR~Cd*A/(2m)
c     and BN~m/(Cd*A) are approximate reciprocals in different unit
c     conventions. Calibrated (not first-principles) via a pooled
c     log10(BN)=SLOPE*log10(BSTAR)+INTCPT regression over the
c     30-object campaign's zone-level (BSTAR, fitted BN) pairs
c     (scratch_rpe/phase2b_bstar_bn_calibration.py, all-zones fit,
c     n=147, R2=0.49, rmse=0.31 dex) -- provisional, same status as
c     this project's other measurement-calibrated constants (G2 floor,
c     LOFT-style correction factors). Window is +/-2*RMSE_DEX (~4x
c     each side in linear BN) around the prior center -- wide enough
c     to stay genuinely a PRIOR, not a forced answer; the GA still
c     does the real fitting inside it.
c
c     Narrows [bn_lo_in,bn_hi_in] by INTERSECTION only -- never widens
c     beyond the caller's own range (same floor-only spirit as G2).
c     Falls back to the caller's unmodified range (ok=.false.) if this
c     zone's BSTAR data is missing/non-positive, or if the prior
c     window doesn't overlap the caller's range at all.
c
c     Output
c       bn_lo_out, bn_hi_out : narrowed range (= bn_lo_in/bn_hi_in
c                              unmodified if ok=.false.)
c       ok                   : .true. if narrowing was applied
c     ============================================================
      implicit double precision (a-h, o-z)
      integer norad_id, nzone, ntle_raw, maxtle
      double precision epz(nzone)
      integer norad_raw(maxtle), epoch_yr_raw(maxtle)
      double precision epoch_day_raw(maxtle), bstar_raw(maxtle)
      double precision bn_lo_in, bn_hi_in, bn_lo_out, bn_hi_out
      logical ok

      double precision SLOPE, INTCPT, RMSE_DEX
      parameter(SLOPE = -0.4105d0, INTCPT = 0.5782d0)
c     Issue #32 Phase 4 (2026-07-25): re-verified this relationship
c     against current (post-G3+trust-gate+noise-matched-apobs) data,
c     same pooled-regression methodology -- held up, if anything
c     slightly tighter (R2 0.491->0.509, rmse 0.3096->0.2689 dex).
c     Center (SLOPE/INTCPT) left unchanged -- single-variable test of
c     the narrower window alone, not compounded with a center shift.
      parameter(RMSE_DEX = 0.2689d0)

      double precision bvals(500), btmp
      double precision bstar_i, bstar_med, log_bn_ctr
      double precision bn_lo_prior, bn_hi_prior
      integer nb, i, j

      bn_lo_out = bn_lo_in
      bn_hi_out = bn_hi_in
      ok = .false.

      nb = 0
      do i = 1, nzone
         call tle_find_bstar(norad_id, epz(i),
     &      norad_raw, epoch_yr_raw, epoch_day_raw, bstar_raw,
     &      ntle_raw, maxtle, bstar_i)
         if (bstar_i .gt. 0.d0) then
            nb = nb + 1
            bvals(nb) = bstar_i
         end if
      end do

      if (nb .lt. 1) return

c     Insertion sort (nb is a per-zone TLE count, always small)
      do i = 2, nb
         btmp = bvals(i)
         j = i - 1
c        Fortran .and. is not short-circuit: test j before bvals(j)
         do while (j .ge. 1)
            if (bvals(j) .le. btmp) exit
            bvals(j+1) = bvals(j)
            j = j - 1
         end do
         bvals(j+1) = btmp
      end do

      if (mod(nb,2) .eq. 1) then
         bstar_med = bvals((nb+1)/2)
      else
         bstar_med = 0.5d0*(bvals(nb/2) + bvals(nb/2+1))
      end if

      log_bn_ctr = SLOPE*dlog10(bstar_med) + INTCPT
      bn_lo_prior = 10.d0**(log_bn_ctr - 2.d0*RMSE_DEX)
      bn_hi_prior = 10.d0**(log_bn_ctr + 2.d0*RMSE_DEX)

      bn_lo_out = max(bn_lo_in, bn_lo_prior)
      bn_hi_out = min(bn_hi_in, bn_hi_prior)

      if (bn_lo_out .ge. bn_hi_out) then
         bn_lo_out = bn_lo_in
         bn_hi_out = bn_hi_in
         return
      end if

c     Only report success if the prior actually narrowed at least one
c     side -- the intersection above can trivially equal the caller's
c     own range when the prior window is wider than it (correct
c     behavior, but not something the caller should log as "applied").
      if (bn_lo_out .gt. bn_lo_in .or. bn_hi_out .lt. bn_hi_in) then
         ok = .true.
      end if

      return
      end

c     ============================================================
      subroutine estimate_bn_floor(epz, smaz, ez, incz, raanz, aopz,
     &   maz, nzone, n_force, ngeo_deg, nsun_deg, nmoon_deg,
     &   WE_rot, EPS_f, FR_rot,
     &   CR_srp, AM_srp, IPSR, ISHAD, PSR_srp, amuS, amuM,
     &   ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &   bn_floor_est, ok)
c
c     Issue #12 (G2): physics-based BN estimate from zone 1's own TLE
c     decay rate ("delta-n-bar/delta-t", expressed here as da/dt --
c     directly related, avoids an unnecessary a<->n conversion since
c     the calibration trial below also measures da/dt).
c
c     Numerical calibration, not a closed-form formula: propagates one
c     short trial arc at a reference BN and scales by
c     (trial da/dt) / (observed da/dt) -- decay rate is ~inversely
c     proportional to BN, so this inverts correctly, and using
c     propagate_ks itself guarantees the estimate can't disagree with
c     the drag model's actual internal unit conventions the way a
c     hand-derived analytic formula risks doing.
c
c     Output
c       bn_floor_est : estimated BN (kg/m2); only meaningful if ok
c       ok           : .false. if the zone's TLE slope is too noisy/
c                      flat/short to trust (caller should leave bn_lo
c                      untouched in that case)
c     ============================================================
      implicit double precision (a-h, o-z)
      common /xy/ pi, d2r, r2d, amue, AU, R_Earth

      integer nzone
      double precision epz(nzone), smaz(nzone), ez(nzone)
      double precision incz(nzone), raanz(nzone), aopz(nzone)
      double precision maz(nzone)
      integer n_force(3), ngeo_deg, nsun_deg, nmoon_deg
      double precision WE_rot, EPS_f, FR_rot
      double precision CR_srp, AM_srp
      integer IPSR, ISHAD
      double precision PSR_srp, amuS, amuM
      integer ndim_atm
      double precision ALT_atm(ndim_atm), DEN_atm(ndim_atm)
      double precision SCH_atm(ndim_atm)
      double precision bn_floor_est
      logical ok

      parameter(max_trial = 400)
      double precision traj_jd(max_trial)
      double precision traj_x(3, max_trial), traj_xd(3, max_trial)
      save traj_jd, traj_x, traj_xd
      double precision a_kep(7), x0(3), xd0(3), cal0(6)
      double precision pek(7)
      double precision slope_obs, intcpt_obs, r2_obs
      double precision slope_trial, sma_t0, sma_tf
      double precision zone_dur, period_d
      integer nrev_trial, idump_trial, exit_code_trial
      parameter(BN_trial = 100.d0)

      ok = .false.
      bn_floor_est = 0.d0

      if (nzone .lt. 3) return

c     Observed da/dt across zone 1's own TLEs (reuses zone_select's
c     proven linfit, matching the issue's "delta-n-bar/delta-t" ask).
      call linfit(epz, smaz, nzone, slope_obs, intcpt_obs, r2_obs)

c     Only a decaying a(t) carries a drag signal: a rising or flat
c     trend (e.g. a luni-solar phase) gave a meaningless "floor"
c     through dabs() until 2026-10-12.
      if (r2_obs .lt. 0.5d0 .or. slope_obs .gt. -1.d-6) return

c     Short trial propagation at BN_trial from the zone's first TLE.
      a_kep(1) = smaz(1)
      a_kep(2) = ez(1)
      a_kep(3) = incz(1)
      a_kep(4) = raanz(1)
      a_kep(5) = aopz(1)
      a_kep(6) = maz(1)
      a_kep(7) = 0.d0
      call oe2car(a_kep, x0, xd0, 1.d-12)
      call jd2cal(epz(1), cal0)

      zone_dur = epz(nzone) - epz(1)
      if (zone_dur .gt. 3.d0) zone_dur = 3.d0
      if (zone_dur .lt. 0.5d0) zone_dur = 0.5d0
      period_d = 2.d0*pi*dsqrt(a_kep(1)**3/amue) / 86400.d0
      nrev_trial = int(zone_dur/period_d) + 2

      idump_trial = 1
      call propagate_ks(
     &   x0, xd0, cal0,
     &   nrev_trial, 360, 1.d-10,
     &   n_force, ngeo_deg, nsun_deg, nmoon_deg,
     &   BN_trial, 1, WE_rot, EPS_f, FR_rot,
     &   CR_srp, AM_srp, IPSR, ISHAD,
     &   PSR_srp, amuS, amuM,
     &   ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &   max_trial, idump_trial,
     &   traj_jd, traj_x, traj_xd,
     &   exit_code_trial)

      if (exit_code_trial .eq. 2 .or. idump_trial .lt. 2) return

      call car2oe(traj_x(1,1), traj_xd(1,1), pek)
      sma_t0 = pek(1)
      call car2oe(traj_x(1,idump_trial), traj_xd(1,idump_trial), pek)
      sma_tf = pek(1)

      slope_trial = (sma_tf - sma_t0) /
     &   (traj_jd(idump_trial) - traj_jd(1))

      if (slope_trial .gt. -1.d-9) return

      bn_floor_est = BN_trial * slope_trial / slope_obs
      if (bn_floor_est .lt. 5.d0) bn_floor_est = 5.d0
      if (bn_floor_est .gt. 500.d0) bn_floor_est = 500.d0
      ok = .true.

      return
      end

c     ============================================================
c     tle_last_perigee — issue #29 follow-up: last-tracked-TLE
c     perigee altitude as a decay-phase-proximity indicator.
c
c     The curated-7 vs. broader-set RPE gap (issue #29) was shown to
c     be largely explained by whether an object's last tracked TLE
c     already sits near end-of-life (low perigee) rather than a
c     uniform accuracy floor (scratch_rpe/diag_issue29_decay_phase.py,
c     issue #29 comment 2026-07-28): predicting objects in the
c     50-object validation set have a median last-TLE perigee of
c     125 km vs. 333 km for objects that never predict a re-entry
c     within the 5-year cap. Reports the raw altitude only — this is
c     NOT a calibrated confidence score (the underlying distributions
c     overlap substantially in the 150-340 km band), just a cheap,
c     already-available proximity indicator for a human reader.
c
c     Reuses tle_evolve's own hp_out (already computed for zone
c     selection whenever orem_run processes this object) — zero new
c     physics, just its last chronological point. Read-only, no
c     fitting or propagation; independent of orem_run so it can be
c     called standalone for reporting even if orem_run itself fails.
c     ============================================================
      subroutine tle_last_perigee(tle_file, norad_id,
     &   perigee_alt, ierr_lp)
      implicit double precision (a-h, o-z)
      character*(*) tle_file
      integer norad_id, ierr_lp
      double precision perigee_alt

      parameter(maxpts_lp = 15000)
      double precision epochs_lp(maxpts_lp), a_lp(maxpts_lp)
      double precision e_lp(maxpts_lp), inc_lp(maxpts_lp)
      double precision raan_lp(maxpts_lp), aop_lp(maxpts_lp)
      double precision ha_lp(maxpts_lp), hp_lp(maxpts_lp)
      double precision ls_lp(maxpts_lp)
      integer npts_lp, ierr_tle_lp

      call tle_evolve(tle_file, norad_id, maxpts_lp,
     &   epochs_lp, a_lp, e_lp, inc_lp,
     &   raan_lp, aop_lp,
     &   ha_lp, hp_lp, ls_lp,
     &   npts_lp, ierr_tle_lp)

      if (ierr_tle_lp .ne. 0 .or. npts_lp .lt. 1) then
         ierr_lp = 1
         perigee_alt = 0.d0
         return
      end if

      ilast = 1
      do i = 2, npts_lp
         if (epochs_lp(i) .gt. epochs_lp(ilast)) ilast = i
      end do
      perigee_alt = hp_lp(ilast)
      ierr_lp = 0

      return
      end
