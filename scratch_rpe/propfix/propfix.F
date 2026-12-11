c     propfix.F -- propagation-only re-entry driver with FIXED (e, BN)
c     (manuscript revision, issue #45; analyses A05-B1 and A14).
c
c     For each job: read the TLE file, take the raw TLE nearest the
c     requested epoch (within 0.01 d, library tle_match_idx), build the
c     osculating zone-start state exactly as orem_run does for a zone's
c     re-entry propagation (orem.F tle_find_osc -> a_kep, rp held fixed
c     when e is overridden -> oe2car -> jd2cal -> propagate_ks with the
c     same step/tolerance/constants), and record the re-entry epoch. No
c     zone selection, GA or RSM: (e, BN) are inputs. With a zone's own
c     zepoch, e_opt and bn_opt from a hindcast_param zones file it
c     reproduces that zone's reentry_jd (validation case).
c
c     Jobs file (lines starting with # are skipped in the header; job
c     lines are read list-directed, TLE path line read with '(A)'):
c       WE_rot EPS_f FR_rot
c       CR AM IPSR ISHAD
c       atm_mode                 (0 static input/ATM.DAT; 1 + space
c                                 weather and diurnal bulge)
c       njobs
c       then per job:
c         tag norad epoch_jd e_ovr bn ngeo nsun nmoon idrag
c         TLE file path
c       e_ovr < 0 keeps the osculating eccentricity (a = a_osc);
c       otherwise a = rp_osc/(1 - e_ovr), as orem.F does with e_opt.
c
c     Output CSV columns:
c       tag,norad,epoch_req,epoch_used,ok,e_used,a_used,bn,ngeo,nsun,
c       nmoon,exit_code,npts,reentry_jd
c       ok = 0: no TLE within 0.01 d or SGP4 failed (no propagation).
c
c     Usage (from the OREM repo root; relative input/ paths):
c       propfix.exe <jobs> <out.csv>
c     One process per jobs file; at most 4 at once (GitHub\CLAUDE.md
c     #1).
c     ============================================================
      program propfix

      implicit double precision (a-h, o-z)
      common /xy/ pi, d2r, r2d, amue, AU, R_Earth

      integer maxtle, max_re, ndim_a
      parameter(maxtle = 100000, max_re = 20000, ndim_a = 291)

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

      double precision traj_jd(max_re), traj_x(3,max_re)
      double precision traj_xd(3,max_re)
      save traj_jd, traj_x, traj_xd

      double precision ALT_a(ndim_a), DEN_a(ndim_a), SCH_a(ndim_a)
      integer natm, ierr_ld, ierr_sw, ierr_a2

      character*256 jobs_file, out_file, buf, tle_path, last_path
      character*32 tag
      integer njob, ij, norad_id, ngeo, nsun, nmoon, idrag
      integer ipsr, ishad, iatm, imatch, n_force(3)
      integer nrev_re, idump_re, iexit, iok
      double precision we, epsf, frr, cr, am
      double precision ep_req, ep_used, e_ovr, bn
      double precision a_osc(7), a_kep(7), x0(3), xd0(3), cal0(6)
      double precision rp, period_d, re_jd
      logical osc_ok

      if (iargc() .lt. 2) stop 'usage: propfix <jobs> <out.csv>'
      call getarg(1, jobs_file)
      call getarg(2, out_file)

      open(unit=20, file=jobs_file, status='old', err=950)
      call pf_next(20, buf)
      read(buf, *) we, epsf, frr
      call pf_next(20, buf)
      read(buf, *) cr, am, ipsr, ishad
      call pf_next(20, buf)
      read(buf, *) iatm
      call pf_next(20, buf)
      read(buf, *) njob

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

c     Same force selection as orem_run (orem.F n_force = 1,1,1)
      n_force(1) = 1
      n_force(2) = 1
      n_force(3) = 1

      open(unit=33, file=out_file, status='unknown')
      write(33,'(A)') 'tag,norad,epoch_req,epoch_used,ok,e_used,'//
     &   'a_used,bn,ngeo,nsun,nmoon,exit_code,npts,reentry_jd'

      last_path = ' '
      ntle_raw = 0
      do ij = 1, njob
         read(20, *) tag, norad_id, ep_req, e_ovr, bn,
     &      ngeo, nsun, nmoon, idrag
         read(20, '(A)') tle_path
         tle_path = adjustl(tle_path)

         if (tle_path .ne. last_path) then
            open(unit=77, file=tle_path, status='old', err=960)
            call read_tle(77, maxtle, names_raw, catid_raw,
     &         norad_raw, epoch_yr_raw, epoch_day_raw,
     &         ndot_raw, nddot_raw, bstar_raw,
     &         ainc_raw, raan_raw, ecc_raw,
     &         aop_raw, ama_raw, amm_raw,
     &         revnum_raw, ntle_raw)
            close(77)
            last_path = tle_path
         end if

         iok = 0
         ep_used = 0.d0
         re_jd = 0.d0
         iexit = 0
         idump_re = 0
         a_kep(1) = 0.d0
         a_kep(2) = 0.d0

         call tle_match_idx(norad_id, ep_req,
     &      norad_raw, epoch_yr_raw, epoch_day_raw,
     &      ntle_raw, maxtle, imatch)
         if (imatch .eq. 0) goto 80
         call tle_epoch2jd(epoch_yr_raw(imatch),
     &      epoch_day_raw(imatch), ep_used)
         call tle_find_osc(norad_id, ep_used,
     &      norad_raw, epoch_yr_raw, epoch_day_raw,
     &      ainc_raw, raan_raw, ecc_raw, aop_raw, ama_raw,
     &      amm_raw, bstar_raw, ntle_raw, maxtle,
     &      a_osc, osc_ok)
         if (.not. osc_ok) goto 80
         iok = 1

c        Zone-start state, as orem.F builds it for the re-entry run
         do k = 1, 6
            a_kep(k) = a_osc(k)
         end do
         a_kep(7) = 0.d0
         if (e_ovr .ge. 0.d0) then
            rp = a_osc(1) * (1.d0 - a_osc(2))
            a_kep(2) = e_ovr
            a_kep(1) = rp / (1.d0 - e_ovr)
         end if

         call oe2car(a_kep, x0, xd0, 1.d-12)
         call jd2cal(ep_used, cal0)

         period_d = 2.d0*pi*dsqrt(a_kep(1)**3/amue) / 86400.d0
         nrev_re = int(5.d0*365.25d0 / period_d) + 1
         if (nrev_re .gt. max_re-1) nrev_re = max_re-1

         idump_re = 1
         call propagate_ks(
     &      x0, xd0, cal0,
     &      nrev_re, 360, 1.d-10,
     &      n_force, ngeo, nsun, nmoon,
     &      bn, idrag, we, epsf, frr,
     &      cr, am, ipsr, ishad,
     &      4.56d-6, 1.32712440018d11, 4.902801076d3,
     &      ALT_a, DEN_a, SCH_a, natm,
     &      max_re, idump_re,
     &      traj_jd, traj_x, traj_xd,
     &      iexit)
         if (iexit .eq. 1) re_jd = traj_jd(idump_re)

 80      continue
         write(33,'(A,A,I6,A,F14.6,A,F14.6,A,I1,A,F10.7,A,F11.4,A,
     &      F9.3,A,I3,A,I2,A,I2,A,I2,A,I6,A,F14.6)')
     &      trim(tag), ',', norad_id, ',', ep_req, ',', ep_used, ',',
     &      iok, ',', a_kep(2), ',', a_kep(1), ',', bn, ',', ngeo,
     &      ',', nsun, ',', nmoon, ',', iexit, ',', idump_re, ',',
     &      re_jd
         write(*,'(A,I4,A,I4,2X,A,A,I2,A,F14.6)') ' [PROGRESS] job ',
     &      ij, '/', njob, trim(tag), '  exit=', iexit,
     &      '  reentry_jd=', re_jd
      end do

      close(20)
      close(33)
      write(*,'(A,A)') ' done -> ', trim(out_file)
      stop

 950  stop 'cannot open jobs file'
 960  stop 'cannot open TLE file'
      end

c     ============================================================
c     pf_next -- next non-blank line not starting with '#'
c     ============================================================
      subroutine pf_next(iu, buf)
      integer iu
      character*(*) buf
 10   read(iu, '(A)', end=20) buf
      if (len_trim(buf) .eq. 0) goto 10
      if (buf(1:1) .eq. '#') goto 10
      buf = adjustl(buf)
      return
 20   stop 'jobs file ended early'
      end
