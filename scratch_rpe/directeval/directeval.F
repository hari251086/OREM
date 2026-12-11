c     directeval.F -- direct-propagation fitness at a zone's fitted
c     (e, BN) (manuscript revision, issue #45; analysis A13).
c
c     For each job: rebuild the zone exactly as hindcast_param.F's zone
c     export does (tle_evolve -> tle_filter -> zone_select, the same
c     library calls and settings orem_run uses with iadapt_zone = 0),
c     take the zone's observations (TLE epochs relative to the zone
c     start, mean apogee; first 500 points, as orem.F caps them) and
c     its SGP4-osculating start state (tle_find_osc), and call the
c     library's rsm_direct_eval at the given (e, BN) with orem_run's
c     step/tolerance and constants. rsm_direct_eval is the
c     un-interpolated fitness rsm_refine uses (src/rsm.F); the zone's
c     rms_fit from orem_run (irefine = 0) is the GA's RSM-interpolated
c     value at the same point, so their ratio is the interpolation
c     optimism of issue #36's Finding 3. No zone logic re-implemented.
c
c     Jobs file (lines starting with # skipped in the header):
c       WE_rot EPS_f FR_rot
c       CR AM IPSR ISHAD
c       atm_mode                 (0 static; 1 + space weather/bulge)
c       nzones_max min_zone_pts max_zone_days primary_max_days r2 slope
c       njobs
c       then per job:
c         tag norad zone zepoch e bn ngeo nsun nmoon
c         TLE file path
c     Jobs sharing a TLE file should be adjacent (zones are rebuilt
c     only when the file changes).
c
c     Output CSV columns:
c       tag,norad,zone,zepoch_req,zepoch_rebuilt,zmatch,nobs,osc_ok,
c       ierr,rms_direct_km
c
c     Usage (from the OREM repo root):  directeval.exe <jobs> <out.csv>
c     ============================================================
      program directeval

      implicit double precision (a-h, o-z)
      common /xy/ pi, d2r, r2d, amue, AU, R_Earth

      integer maxtle, ndim_a, maxp, mxz
      parameter(maxtle = 100000, ndim_a = 291, maxp = 15000, mxz = 50)

      character*24 names_raw(maxtle)
      character*5 catid_raw(maxtle)
      integer norad_raw(maxtle), epoch_yr_raw(maxtle)
      integer revnum_raw(maxtle)
      double precision epoch_day_raw(maxtle)
      double precision ndot_raw(maxtle), nddot_raw(maxtle)
      double precision bstar_raw(maxtle)
      double precision ainc_raw(maxtle), raan_raw(maxtle)
      double precision ecc_raw(maxtle), aop_raw(maxtle)
      double precision ama_raw(maxtle), amm_raw(maxtle)
      integer ntle_raw
      save names_raw, catid_raw, norad_raw, epoch_yr_raw
      save revnum_raw, epoch_day_raw, ndot_raw, nddot_raw
      save bstar_raw, ainc_raw, raan_raw, ecc_raw, aop_raw
      save ama_raw, amm_raw

      double precision ep(maxp), a_t(maxp), e_t(maxp), inc_t(maxp)
      double precision ra_t(maxp), ap_t(maxp), ha_t(maxp), hp_t(maxp)
      double precision ls_t(maxp)
      integer mask(maxp)
      save ep, a_t, e_t, inc_t, ra_t, ap_t, ha_t, hp_t, ls_t, mask
      integer npts, ierr_tle, nfilt, nrem, ngaps
      integer zs(mxz), ze(mxz), nzs

      double precision tobs(500), apobs(500)
      double precision ALT_a(ndim_a), DEN_a(ndim_a), SCH_a(ndim_a)
      integer natm, ierr_ld, ierr_sw, ierr_a2

      character*256 jobs_file, out_file, buf, tle_path, last_path
      character*32 tag
      integer njob, ij, norad_id, last_norad, iz, nzone, i, j, k
      integer ngeo, nsun, nmoon, ipsr, ishad, iatm, n_force(3)
      integer nzmax, minpts, iok, izm, ierr_de
      double precision we, epsf, frr, cr, am
      double precision zdays, pmaxd, r2t, slt
      double precision zep_req, zep, e_c, bn_c, rms_d, a_osc(7)
      logical osc_ok

      if (iargc() .lt. 2) stop 'usage: directeval <jobs> <out.csv>'
      call getarg(1, jobs_file)
      call getarg(2, out_file)

      open(unit=20, file=jobs_file, status='old', err=950)
      call de_next(20, buf)
      read(buf, *) we, epsf, frr
      call de_next(20, buf)
      read(buf, *) cr, am, ipsr, ishad
      call de_next(20, buf)
      read(buf, *) iatm
      call de_next(20, buf)
      read(buf, *) nzmax, minpts, zdays, pmaxd, r2t, slt
      call de_next(20, buf)
      read(buf, *) njob
      if (nzmax .gt. mxz) stop 'nzones_max > mxz (50)'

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
      end if
      n_force(1) = 1
      n_force(2) = 1
      n_force(3) = 1

      open(unit=33, file=out_file, status='unknown')
      write(33,'(A)') 'tag,norad,zone,zepoch_req,zepoch_rebuilt,'//
     &   'zmatch,nobs,osc_ok,ierr,rms_direct_km'

      last_path = ' '
      last_norad = -1
      nzs = 0
      do ij = 1, njob
         read(20, *) tag, norad_id, iz, zep_req, e_c, bn_c,
     &      ngeo, nsun, nmoon
         read(20, '(A)') tle_path
         tle_path = adjustl(tle_path)

         if (tle_path .ne. last_path .or. norad_id .ne. last_norad)
     &      then
            open(unit=77, file=tle_path, status='old', err=960)
            call read_tle(77, maxtle, names_raw, catid_raw,
     &         norad_raw, epoch_yr_raw, epoch_day_raw,
     &         ndot_raw, nddot_raw, bstar_raw,
     &         ainc_raw, raan_raw, ecc_raw,
     &         aop_raw, ama_raw, amm_raw,
     &         revnum_raw, ntle_raw)
            close(77)
c           zone rebuild: hindcast_param.F's zone export, verbatim
            nzs = 0
            call tle_evolve(trim(tle_path), norad_id, maxp,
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
            last_path = tle_path
            last_norad = norad_id
         end if

         zep = 0.d0
         izm = 0
         nzone = 0
         iok = 0
         ierr_de = -1
         rms_d = -1.d0
         if (iz .lt. 1 .or. iz .gt. nzs) goto 80
         zep = ep(zs(iz))
         if (dabs(zep - zep_req) .lt. 1.d-3) izm = 1
         nzone = ze(iz) - zs(iz) + 1
         if (nzone .gt. 500) nzone = 500
         do i = 1, nzone
            tobs(i) = ep(zs(iz) + i - 1) - zep
            apobs(i) = ha_t(zs(iz) + i - 1)
         end do
         call tle_find_osc(norad_id, zep,
     &      norad_raw, epoch_yr_raw, epoch_day_raw,
     &      ainc_raw, raan_raw, ecc_raw, aop_raw, ama_raw,
     &      amm_raw, bstar_raw, ntle_raw, maxtle,
     &      a_osc, osc_ok)
         if (.not. osc_ok) goto 80
         iok = 1
         call rsm_direct_eval(
     &      a_osc(1), a_osc(2), a_osc(3), a_osc(4), a_osc(5),
     &      a_osc(6),
     &      zep, ep(zs(iz) + nzone - 1) - zep,
     &      e_c, bn_c,
     &      tobs, apobs, nzone,
     &      360, 1.d-10,
     &      n_force, ngeo, nsun, nmoon,
     &      we, epsf, frr,
     &      cr, am, ipsr, ishad,
     &      4.56d-6, 1.32712440018d11, 4.902801076d3,
     &      ALT_a, DEN_a, SCH_a, natm,
     &      rms_d, ierr_de)

 80      continue
         write(33,'(A,A,I6,A,I2,A,F14.6,A,F14.6,A,I1,A,I4,A,I1,A,
     &      I2,A,F12.4)')
     &      trim(tag), ',', norad_id, ',', iz, ',', zep_req, ',', zep,
     &      ',', izm, ',', nzone, ',', iok, ',', ierr_de, ',', rms_d
         write(*,'(A,I4,A,I4,2X,A,A,F10.4)') ' [PROGRESS] job ', ij,
     &      '/', njob, trim(tag), '  rms_direct=', rms_d
      end do

      close(20)
      close(33)
      write(*,'(A,A)') ' done -> ', trim(out_file)
      stop

 950  stop 'cannot open jobs file'
 960  stop 'cannot open TLE file'
      end

c     ============================================================
      subroutine de_next(iu, buf)
      integer iu
      character*(*) buf
 10   read(iu, '(A)', end=20) buf
      if (len_trim(buf) .eq. 0) goto 10
      if (buf(1:1) .eq. '#') goto 10
      buf = adjustl(buf)
      return
 20   stop 'jobs file ended early'
      end
