c     hindcast_param.F -- parameterised lead-time hindcast driver
c     (manuscript revision, issue #45; analysis A00).
c
c     Same pipeline as scratch_rpe/manuscript23/manuscript23_leadtime.F
c     (one orem_run call per (object, lead) run of a manifest), but
c     every orem_run argument, the atmosphere mode, the manifest and the
c     output prefix come from a config file, so the paper's variants (space
c     weather, third-body order, window length, GA seed, control set)
c     run through ONE driver. With scratch_rpe/hindcast_param/
c     default.cfg it reproduces the manuscript23 results files.
c
c     Extra per-zone output (not available from orem_run): the zone's
c     end epoch, TLE count, linear-fit R2 and slope at selection time,
c     obtained by re-running the library's own tle_evolve -> tle_filter
c     -> zone_select sequence exactly as orem_run does (orem.F:299-363;
c     iadapt_zone=0 only) -- no zone logic is re-implemented here.
c     zmatch=1 confirms the recomputed start epoch equals orem_run's.
c
c     Config (one item per line, list-directed; lines starting with #
c     are skipped):
c       manifest path            (first line nrun; then per run
c                                 "norad yr mo dy lead" + TLE path)
c       output prefix            (writes <prefix>_summary[_part].csv,
c                                 <prefix>_zones[_part].csv)
c       nzones_max min_zone_pts max_zone_days primary_max_days r2 slope
c       bn_min bn_max n_bn_sweep idrag iadapt_zone irefine
c       ipop maxgen nbits_e nbits_a pc pm seed
c       ngeo nsun nmoon
c       WE_rot EPS_f FR_rot
c       CR AM IPSR ISHAD
c       atm_mode                 (0 = static input/ATM.DAT,
c                                 1 = + space weather and diurnal bulge:
c                                 input/SW-All.csv + input/ATM2D.DAT,
c                                 aborts if either fails to load)
c       [options]                optional last line (issue #45):
c                                 iopt_fit_unscaled iopt_no_g3_prior
c                                 (src/orem_opts.F); absent = 0 0,
c                                 OREM's validated behaviour
c
c     Usage (from the OREM repo root; relative input/ paths):
c       hindcastparam.exe <cfg> [run_start run_end]
c     At most 4 processes at once (GitHub\CLAUDE.md #1); orem.F uses
c     SAVE'd arrays, so processes, never threads.
c     ============================================================
      program hindcast_param
      use orem_opts

      implicit double precision (a-h, o-z)
      common /xy/ pi, d2r, r2d, amue, AU, R_Earth

      integer ndim_a, mxz, maxrun, maxp
      parameter(ndim_a = 291, mxz = 50, maxrun = 400, maxp = 15000)

      double precision ALT_a(ndim_a), DEN_a(ndim_a), SCH_a(ndim_a)
      integer natm, ierr_ld

      double precision reentry(mxz), e_opt(mxz), bn_opt(mxz)
      double precision rms_o(mxz), zepoch(mxz), rpe(mxz)
      double precision t_obs(6), t_mean, t_std
      integer nzu, ierr, nzv
      integer zstat(mxz)
      double precision bnb_t(10), tb_t(10)
      integer nbv_t
      logical got_opt

c     config
      character*256 cfg_file, man_file, out_pre, buf
      integer nzmax, minpts, nbsw, idrag, iadapt, irefine
      integer ipop, maxgen, nbe, nba, ngeo, nsun, nmoon
      integer ipsr, ishad, iatm
      double precision zdays, pmaxd, r2t, slt, bnmin, bnmax
      double precision pc, pm, seed, we, epsf, frr, cr, am

c     manifest
      integer nrun, io, iz, nre, izp, io_start, io_end, iarg
      integer norad(maxrun), lead(maxrun)
      integer iyr(maxrun), imo(maxrun), idy(maxrun)
      character*256 tle_file(maxrun)
      character*300 sum_name, zon_name
      character*16 arg_str
      double precision t_obs_jd, horiz, rpe_ens, rpe_pri, t_pri

c     zone export (library re-run of orem_run's selection steps)
      double precision ep(maxp), a_t(maxp), e_t(maxp), inc_t(maxp)
      double precision ra_t(maxp), ap_t(maxp), ha_t(maxp), hp_t(maxp)
      double precision ls_t(maxp)
      integer mask(maxp), npts, ierr_tle, nfilt, nrem, ngaps
      integer zs(mxz), ze(mxz), nzs, j, k, npz, izm
      double precision slope, xint, r2v, zend_ep

      integer ierr_sw, ierr_a2

      iarg = iargc()
      if (iarg .lt. 1) stop 'usage: hindcastparam <cfg> [start end]'
      call getarg(1, cfg_file)

c     --- config ---
      open(unit=20, file=cfg_file, status='old', err=950)
      call next_line(20, buf)
      man_file = buf
      call next_line(20, buf)
      out_pre = buf
      call next_line(20, buf)
      read(buf, *) nzmax, minpts, zdays, pmaxd, r2t, slt
      call next_line(20, buf)
      read(buf, *) bnmin, bnmax, nbsw, idrag, iadapt, irefine
      call next_line(20, buf)
      read(buf, *) ipop, maxgen, nbe, nba, pc, pm, seed
      call next_line(20, buf)
      read(buf, *) ngeo, nsun, nmoon
      call next_line(20, buf)
      read(buf, *) we, epsf, frr
      call next_line(20, buf)
      read(buf, *) cr, am, ipsr, ishad
      call next_line(20, buf)
      read(buf, *) iatm
      call next_line_opt(20, buf, got_opt)
      if (got_opt) read(buf, *) iopt_fit_unscaled, iopt_no_g3_prior
      close(20)
      if (iopt_fit_unscaled .ne. 0 .or. iopt_no_g3_prior .ne. 0)
     &   write(*,'(A,I2,A,I2)') ' [INFO] options: fit_unscaled=',
     &   iopt_fit_unscaled, ' no_g3_prior=', iopt_no_g3_prior
      if (nzmax .gt. mxz) stop 'nzones_max > mxz (50)'

c     --- manifest ---
      open(unit=21, file=man_file, status='old', err=960)
      read(21, *) nrun
      if (nrun .gt. maxrun) stop 'raise maxrun'
      do io = 1, nrun
         read(21, *) norad(io), iyr(io), imo(io), idy(io), lead(io)
         read(21, '(A)') tle_file(io)
      end do
      close(21)

      io_start = 1
      io_end = nrun
      sum_name = trim(out_pre)//'_summary.csv'
      zon_name = trim(out_pre)//'_zones.csv'
      if (iarg .ge. 3) then
         call getarg(2, arg_str)
         read(arg_str, *) io_start
         call getarg(3, arg_str)
         read(arg_str, *) io_end
         if (io_end .gt. nrun) io_end = nrun
         write(sum_name, '(A,A,I3.3,A,I3.3,A)') trim(out_pre),
     &      '_summary_part_', io_start, '_', io_end, '.csv'
         write(zon_name, '(A,A,I3.3,A,I3.3,A)') trim(out_pre),
     &      '_zones_part_', io_start, '_', io_end, '.csv'
      end if

      call init_constants()
      natm = ndim_a
      call atm_load('input/ATM.DAT', ALT_a, DEN_a, SCH_a,
     &              ndim_a, natm, ierr_ld)
      if (ierr_ld .ne. 0) stop 'cannot read input/ATM.DAT'

      if (iatm .eq. 1) then
         call sw_load('input/SW-All.csv', ierr_sw)
         call atm2d_load('input/ATM2D.DAT', ierr_a2)
         if (ierr_sw .ne. 0 .or. ierr_a2 .ne. 0)
     &      stop 'atm_mode=1 but SW-All.csv/ATM2D.DAT failed to load'
         write(*,'(A)') ' [SW] epoch-resolved density + diurnal bulge'
      else
         write(*,'(A)') ' [ATM] static input/ATM.DAT'
      end if

      open(unit=33, file=sum_name, status='unknown')
      write(33,'(A)') 'run_idx,norad,lead_days,ierr,nzones,nvalid,'//
     &   'npred,primary_zone,primary_reentry_jd,primary_rpe_pct,'//
     &   't_mean,t_std,ens_rpe_pct,zepoch1,decay_jd'
      open(unit=34, file=zon_name, status='unknown')
      write(34,'(A)') 'run_idx,norad,lead_days,zone,e_opt,bn_opt,'//
     &   'reentry_jd,rpe_pct,zstat,zepoch,rms_fit,'//
     &   'zone_end_epoch,zone_npts,zone_r2,zone_slope,zmatch'

      do io = io_start, io_end
         write(*,'(/,A,I3,A,I6,A,I4,A)') ' ===== run ', io, ': NORAD ',
     &      norad(io), '  lead ', lead(io), ' d'

         t_obs(1) = dble(iyr(io))
         t_obs(2) = dble(imo(io))
         t_obs(3) = dble(idy(io))
         t_obs(4) = 0.d0
         t_obs(5) = 0.d0
         t_obs(6) = 0.d0
         call cal2jd(t_obs, t_obs_jd)

         call orem_run(
     &      trim(tle_file(io)), norad(io),
     &      t_obs, nzmax, minpts, zdays, pmaxd, r2t, slt,
     &      bnmin, bnmax, nbsw, idrag, iadapt, irefine,
     &      ipop, maxgen, nbe, nba, pc, pm, seed,
     &      ngeo, nsun, nmoon,
     &      we, epsf, frr,
     &      cr, am, ipsr, ishad,
     &      4.56d-6, 1.32712440018d11, 4.902801076d3,
     &      ALT_a, DEN_a, SCH_a, natm,
     &      reentry, e_opt, bn_opt, rms_o,
     &      zepoch, nzu,
     &      zstat, nzv,
     &      rpe, t_mean, t_std,
     &      bnb_t, tb_t, nbv_t, ierr)

         if (ierr .ne. 0 .and. ierr .ne. 3) then
            write(*,'(A,I3)') '  pipeline error ierr=', ierr
            write(33,'(I4,A,I6,A,I4,A,I3,A,F13.4)') io, ',', norad(io),
     &         ',', lead(io), ',', ierr, ',,,,,,,,,,,', t_obs_jd
            goto 90
         end if

c        PRIMARY = latest zone with a predicted re-entry; ensemble =
c        orem_run's own t_mean (median). Same definitions as
c        manuscript23_leadtime.F, including its ensemble denominator
c        (decay - zepoch(1)); analysis A01 re-normalises downstream.
         nre = 0
         izp = 0
         do iz = 1, nzu
            if (reentry(iz) .gt. 0.d0) then
               nre = nre + 1
               izp = iz
            end if
         end do
         rpe_ens = 0.d0
         rpe_pri = 0.d0
         t_pri = 0.d0
         horiz = t_obs_jd - zepoch(1)
         if (nre .ge. 1 .and. horiz .gt. 0.d0) then
            rpe_ens = (t_mean - t_obs_jd) / horiz * 100.d0
            t_pri = reentry(izp)
            rpe_pri = rpe(izp)
         end if

c        Zone export: re-run orem_run's own selection steps
         nzs = 0
         if (iadapt .eq. 0) then
            call tle_evolve(trim(tle_file(io)), norad(io), maxp,
     &         ep, a_t, e_t, inc_t, ra_t, ap_t, ha_t, hp_t, ls_t,
     &         npts, ierr_tle)
            if (ierr_tle .eq. 0) then
               call tle_filter(ep, ha_t, e_t, npts,
     &            4.0d0, 6.0d0, 30.0d0, 20,
     &            mask, nfilt, nrem, ngaps)
               if (nrem .gt. 0) then
                  k = 0
                  do j = 1, npts
                     if (mask(j) .eq. 1) then
                        k = k + 1
                        ep(k) = ep(j)
                        ha_t(k) = ha_t(j)
                     end if
                  end do
                  npts = k
               end if
               call zone_select(ep, ha_t, npts, minpts, zdays, pmaxd,
     &            r2t, slt, nzmax, zs, ze, nzs)
            end if
         end if

         do iz = 1, nzu
            zend_ep = 0.d0
            npz = 0
            r2v = 0.d0
            slope = 0.d0
            izm = 0
            if (iz .le. nzs) then
               zend_ep = ep(ze(iz))
               npz = ze(iz) - zs(iz) + 1
               call linfit(ep(zs(iz)), ha_t(zs(iz)), npz,
     &                     slope, xint, r2v)
               if (dabs(ep(zs(iz)) - zepoch(iz)) .lt. 1.d-6) izm = 1
            end if
            write(34,'(I4,A,I6,A,I4,A,I2,A,F9.6,A,F8.3,A,F13.4,A,
     &         F10.3,A,I2,A,F13.4,A,F14.4,A,F13.4,A,I5,A,F8.5,A,
     &         F10.4,A,I1)')
     &         io, ',', norad(io), ',', lead(io), ',', iz, ',',
     &         e_opt(iz), ',', bn_opt(iz), ',', reentry(iz), ',',
     &         rpe(iz), ',', zstat(iz), ',', zepoch(iz), ',', rms_o(iz),
     &         ',', zend_ep, ',', npz, ',', r2v, ',', slope, ',', izm
         end do

         write(33,'(I4,A,I6,A,I4,A,I3,A,I2,A,I2,A,I2,A,I2,A,F13.4,
     &      A,F10.3,A,F13.4,A,F9.2,A,F10.3,A,F13.4,A,F13.4)')
     &      io, ',', norad(io), ',', lead(io), ',', ierr, ',', nzu,
     &      ',', nzv, ',', nre, ',', izp, ',', t_pri, ',', rpe_pri,
     &      ',', t_mean, ',', t_std, ',', rpe_ens, ',', zepoch(1),
     &      ',', t_obs_jd

         if (nre .ge. 1) then
            write(*,'(A,I2,A,F9.2,A,F9.2,A)') '  PRIMARY Z', izp,
     &         ' RPE=', rpe_pri, '%   ENSEMBLE RPE=', rpe_ens, '%'
         else
            write(*,'(A)') '  no zone predicted a re-entry'
         end if

 90      continue
         write(*,'(A,I3,A,I3,A,I3)') ' [PROGRESS] run ', io,
     &      ' done (chunk ', io_start, '-', io_end
      end do

      close(33)
      close(34)
      write(*,'(/,A,A)') ' campaign complete -> ', trim(sum_name)
      stop

 950  stop 'cannot open config file'
 960  stop 'cannot open manifest file'
      end

c     ============================================================
c     next_line -- read the next non-blank line that does not start
c     with '#' into buf
c     ============================================================
      subroutine next_line(iu, buf)
      integer iu
      character*(*) buf
 10   read(iu, '(A)', end=20) buf
      if (len_trim(buf) .eq. 0) goto 10
      if (buf(1:1) .eq. '#') goto 10
      buf = adjustl(buf)
      return
 20   stop 'config file ended early'
      end

c     ============================================================
c     next_line_opt -- as next_line, but end of file is allowed:
c     got = .false. if no further non-comment line exists
c     ============================================================
      subroutine next_line_opt(iu, buf, got)
      integer iu
      character*(*) buf
      logical got
      got = .false.
 10   read(iu, '(A)', end=20) buf
      if (len_trim(buf) .eq. 0) goto 10
      if (buf(1:1) .eq. '#') goto 10
      buf = adjustl(buf)
      got = .true.
 20   return
      end
