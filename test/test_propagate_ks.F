c     test_propagate_ks.F — Tests for refactored propagate_ks
c     -------------------------------------------------------
c     Compile:
c       ifx test_propagate_ks.F ksrop/propagate_ks.F
c            ksrop/Subrouts.F ksrop/Legendre.F
c            /exe:test_propagate_ks.exe
c     Run: ./test_propagate_ks.exe
c     -------------------------------------------------------
      program test_propagate_ks

      implicit double precision (a-h, o-z)
      common /xy/ pi, d2r, r2d, amue, AU, R_Earth

      parameter(ndim_atm = 291)
      parameter(max_pts = 3601)

      dimension x0(3), xd0(3), cal0(6)
      dimension n_force(3)
      dimension ALT_atm(ndim_atm), DEN_atm(ndim_atm)
      dimension SCH_atm(ndim_atm)
      dimension traj_jd(max_pts)
      dimension traj_x(3,max_pts), traj_xd(3,max_pts)

      integer npass, nfail, exit_code, idump
      dimension x_ref(3), v_ref(3)
      character*10 cname

      npass = 0
      nfail = 0

      write(*,*) '=============================================='
      write(*,*) ' propagate_ks Subroutine Test Suite'
      write(*,*) '=============================================='

c     --- Initialize constants from const_new.dat ---
      call init_constants()

c     --- Build atmosphere table (same as driver_KS) ---
      call atm_load('input/ATM.DAT', ALT_atm, DEN_atm, SCH_atm,
     &              ndim_atm, natm_ld, ierr_ld)
      if (ierr_ld .ne. 0) goto 900

c     ==============================================================
c     T1: Two-body propagation — energy conservation
c     All perturbations off, 1 rev, 360 steps
c     ==============================================================
      write(*,*) ''
      write(*,*) '  --- Two-body tests ---'

      x0(1) = 0.d0
      x0(2) = -5888.9727d0
      x0(3) = -3400.d0
      xd0(1) = 9.5d0
      xd0(2) = 0.d0
      xd0(3) = 0.d0
      cal0(1) = 2016.d0
      cal0(2) = 9.d0
      cal0(3) = 20.d0
      cal0(4) = 0.d0
      cal0(5) = 0.d0
      cal0(6) = 0.d0

      n_force(1) = 0
      n_force(2) = 0
      n_force(3) = 0

      call propagate_ks(
     &   x0, xd0, cal0,
     &   1, 360, 1.d-15,
     &   n_force, 0, 0, 0,
     &   50.d0, 0, 7.2921150d-5, 3.35281066d-3, 1.d0,
     &   1.2d0, 0.01d0, 0, 1,
     &   4.56d-6, 1.32712440018d11, 4.902801076d3,
     &   ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &   max_pts, idump,
     &   traj_jd, traj_x, traj_xd,
     &   exit_code)

      if (exit_code .eq. 0) then
         write(*,*) '  [PASS]  T1 exit_code = 0'
         npass = npass + 1
      else
         write(*,'(A,I3)')
     &      '  [FAIL]  T1 exit_code =', exit_code
         nfail = nfail + 1
      end if

c     T2: Correct number of output points (1 initial + nrev = 2)
      if (idump .eq. 2) then
         write(*,*) '  [PASS]  T2 idump = 2'
         npass = npass + 1
      else
         write(*,'(A,I6)')
     &      '  [FAIL]  T2 idump =', idump
         nfail = nfail + 1
      end if

c     T3: Energy conservation (E0 ≈ Ef)
      rmag0 = dsqrt(traj_x(1,1)**2 + traj_x(2,1)**2
     &            + traj_x(3,1)**2)
      vmag0 = dsqrt(traj_xd(1,1)**2 + traj_xd(2,1)**2
     &            + traj_xd(3,1)**2)
      energy0 = 0.5d0*vmag0**2 - amue/rmag0

      rmag1 = dsqrt(traj_x(1,idump)**2
     &            + traj_x(2,idump)**2
     &            + traj_x(3,idump)**2)
      vmag1 = dsqrt(traj_xd(1,idump)**2
     &            + traj_xd(2,idump)**2
     &            + traj_xd(3,idump)**2)
      energy1 = 0.5d0*vmag1**2 - amue/rmag1

      de_rel = dabs(energy1 - energy0)/dabs(energy0)
      if (de_rel .lt. 1.d-8) then
         write(*,*) '  [PASS]  T3 energy conserved'
         npass = npass + 1
      else
         write(*,'(A,E12.4)')
     &      '  [FAIL]  T3 energy rel err=', de_rel
         nfail = nfail + 1
      end if

c     T4: Orbit closure (|dr| < 0.1 km after 1 rev)
      dr = dsqrt(
     &   (traj_x(1,idump)-traj_x(1,1))**2 +
     &   (traj_x(2,idump)-traj_x(2,1))**2 +
     &   (traj_x(3,idump)-traj_x(3,1))**2)
      if (dr .lt. 0.1d0) then
         write(*,*) '  [PASS]  T4 orbit closure < 0.1 km'
         npass = npass + 1
      else
         write(*,'(A,F12.6,A)')
     &      '  [FAIL]  T4 orbit closure dr=',dr,' km'
         nfail = nfail + 1
      end if

c     T5: Julian dates are monotonically increasing
      imon = 1
      do i = 2, idump
         if (traj_jd(i) .le. traj_jd(i-1)) imon = 0
      end do
      if (imon .eq. 1) then
         write(*,*) '  [PASS]  T5 JD monotonic'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  T5 JD not monotonic'
         nfail = nfail + 1
      end if

c     ==============================================================
c     T6: Multiple revolutions (10 rev, 360 steps)
c     ==============================================================
      write(*,*) ''
      write(*,*) '  --- Multi-revolution ---'

      call propagate_ks(
     &   x0, xd0, cal0,
     &   10, 360, 1.d-15,
     &   n_force, 0, 0, 0,
     &   50.d0, 0, 7.2921150d-5, 3.35281066d-3, 1.d0,
     &   1.2d0, 0.01d0, 0, 1,
     &   4.56d-6, 1.32712440018d11, 4.902801076d3,
     &   ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &   max_pts, idump,
     &   traj_jd, traj_x, traj_xd,
     &   exit_code)

      if (exit_code .eq. 0 .and. idump .eq. 11) then
         write(*,*) '  [PASS]  T6 10rev exit=0, 11 pts'
         npass = npass + 1
      else
         write(*,'(A,I3,A,I6)')
     &      '  [FAIL]  T6 exit=',exit_code,' idump=',idump
         nfail = nfail + 1
      end if

c     ==============================================================
c     T7: Re-entry detection (low perigee orbit with drag)
c     ==============================================================
      write(*,*) ''
      write(*,*) '  --- Re-entry detection ---'

c     LEO orbit with drag enabled — should decay and trigger
c     re-entry within several revolutions
      x0(1) = 6578.d0
      x0(2) = 0.d0
      x0(3) = 0.d0
      xd0(1) = 0.d0
      xd0(2) = 7.2d0
      xd0(3) = 2.5d0

      n_force(1) = 1
      n_force(2) = 0
      n_force(3) = 0

      call propagate_ks(
     &   x0, xd0, cal0,
     &   5000, 360, 1.d-15,
     &   n_force, 2, 0, 0,
     &   10.d0, 1, 7.2921150d-5, 3.35281066d-3, 1.d0,
     &   1.2d0, 0.01d0, 0, 1,
     &   4.56d-6, 1.32712440018d11, 4.902801076d3,
     &   ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &   max_pts, idump,
     &   traj_jd, traj_x, traj_xd,
     &   exit_code)

      if (exit_code .eq. 1) then
         write(*,*) '  [PASS]  T7 re-entry detected (code=1)'
         npass = npass + 1
      else if (exit_code .eq. 2) then
         write(*,*) '  [PASS]  T7 diverged before reentry'
         npass = npass + 1
      else
         write(*,'(A,I3)')
     &      '  [FAIL]  T7 expected exit 1 or 2, got',
     &      exit_code
         nfail = nfail + 1
      end if

c     T8: idump < max_pts for early termination
      if (idump .lt. max_pts .and. idump .gt. 0) then
         write(*,*) '  [PASS]  T8 early termination idump ok'
         npass = npass + 1
      else
         write(*,'(A,I6)')
     &      '  [FAIL]  T8 idump=', idump
         nfail = nfail + 1
      end if

c     T9: Last trajectory point is physical
      rmag1 = dsqrt(traj_x(1,idump)**2
     &            + traj_x(2,idump)**2
     &            + traj_x(3,idump)**2)
      if (rmag1 .gt. 0.d0 .and. rmag1 .eq. rmag1) then
         write(*,*) '  [PASS]  T9 last state physical'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  T9 last state not physical'
         nfail = nfail + 1
      end if

c     ==============================================================
c     T10: Input arrays not modified by subroutine
c     ==============================================================
      write(*,*) ''
      write(*,*) '  --- Input preservation ---'

      x0(1) = 7000.d0
      x0(2) = 0.d0
      x0(3) = 0.d0
      xd0(1) = 0.d0
      xd0(2) = 7.5d0
      xd0(3) = 0.d0
      n_force(1) = 0
      n_force(2) = 0
      n_force(3) = 0

      call propagate_ks(
     &   x0, xd0, cal0,
     &   1, 36, 1.d-15,
     &   n_force, 0, 0, 0,
     &   50.d0, 0, 7.2921150d-5, 3.35281066d-3, 1.d0,
     &   1.2d0, 0.01d0, 0, 1,
     &   4.56d-6, 1.32712440018d11, 4.902801076d3,
     &   ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &   max_pts, idump,
     &   traj_jd, traj_x, traj_xd,
     &   exit_code)

      if (dabs(x0(1) - 7000.d0) .lt. 1.d-10 .and.
     &    dabs(xd0(2) - 7.5d0) .lt. 1.d-10) then
         write(*,*) '  [PASS]  T10 inputs preserved'
         npass = npass + 1
      else
         write(*,*) '  [FAIL]  T10 inputs modified'
         nfail = nfail + 1
      end if

c     ==============================================================
c     T11-T12: start state = input state (v1.53, KSROP #38). Until
c     v1.52 propagate_ks passed x0/xd0 through car2oe/oe2car, whose
c     arc cosines near +-1 moved these two periapsis starts by
c     1.5e-8 and 2.1e-8 rad in true anomaly. Elements (a, e, i,
c     raan, aop, nu): (6878.1363, 0.001, 76, 45, 45, 0) and
c     (7000, 0.05, 76, 90, 45, 0); states to 17 digits.
c     ==============================================================
      write(*,*) ''
      write(*,*) '  --- Start state ---'

      do k = 1, 2
         if (k .eq. 1) then
            x0(1)  =  2.60447518179150347d+03
            x0(2)  =  4.26678298190850001d+03
            x0(3)  =  4.71438869472406350d+03
            xd0(1) = -4.73186212379612225d+00
            xd0(2) = -2.88836285260840597d+00
            xd0(3) =  5.22825683799819352d+00
         else
            x0(1)  = -1.13757967575859243d+03
            x0(2)  =  4.70226009489054104d+03
            x0(3)  =  4.56258287391045360d+03
            xd0(1) = -1.35710325934171316d+00
            xd0(2) = -5.60967520520526630d+00
            xd0(3) =  5.44304387740709394d+00
         end if

         call propagate_ks(
     &      x0, xd0, cal0,
     &      1, 36, 1.d-15,
     &      n_force, 0, 0, 0,
     &      50.d0, 0, 7.2921150d-5, 3.35281066d-3, 1.d0,
     &      1.2d0, 0.01d0, 0, 1,
     &      4.56d-6, 1.32712440018d11, 4.902801076d3,
     &      ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &      max_pts, idump,
     &      traj_jd, traj_x, traj_xd,
     &      exit_code)

         drs = 0.d0
         dvs = 0.d0
         do i = 1,3
            drs = drs + (traj_x(i,1) - x0(i))**2
            dvs = dvs + (traj_xd(i,1) - xd0(i))**2
         end do
         drs = dsqrt(drs/(x0(1)**2 + x0(2)**2 + x0(3)**2))
         dvs = dsqrt(dvs/(xd0(1)**2 + xd0(2)**2 + xd0(3)**2))
         if (exit_code .eq. 0 .and. drs .lt. 1.d-13 .and.
     &       dvs .lt. 1.d-13) then
            write(*,'(A,I2,A,2ES9.1)') '  [PASS]  T', 10+k,
     &         ' start = input state, rel', drs, dvs
            npass = npass + 1
         else
            write(*,'(A,I2,A,2ES9.1)') '  [FAIL]  T', 10+k,
     &         ' start = input state, rel', drs, dvs
            nfail = nfail + 1
         end if
      end do

c     ==============================================================
c     T13-T16: 30 days against a Cartesian integration (v1.54,
c     KSROP#40). Zonal geopotential to degree 20; T13-T15 with the
c     Sun (degree 2) and the Moon (degree 3), T16 without them; no
c     drag, no SRP; 144 steps per revolution. The end states come
c     from KSROP's scratch_gmat/thirdbody_cart_ref.F (no KS elements,
c     11520 steps per revolution, the m = 0 rows of this repo's
c     EGM2008 file), moved here over the small time difference.
c     v1.53.1 is off by 200 km, 31 km, 3.9 km and 518 m: w did not
c     follow the motion of the Sun and the Moon, and the Legendre
c     values in the time element were one Gill stage old.
c     ==============================================================
      write(*,*) ''
      write(*,*) '  --- 30 days against a Cartesian integration ---'

      cal0(1) = 2016.d0
      cal0(2) = 9.d0
      cal0(3) = 20.d0
      cal0(4) = 0.d0
      cal0(5) = 0.d0
      cal0(6) = 0.d0

      do k = 1, 4
         n_force(1) = 1
         n_force(2) = 1
         n_force(3) = 1
         dlim = 5.d0
         if (k .eq. 1) then
            cname = 'GTO'
            nrv = 67
            x0(1)  = -2.90547328482184639d+02
            x0(2)  = -7.51611460157457259d+03
            x0(3)  = -6.27336725163572055d+02
            xd0(1) =  8.79095182611307635d+00
            xd0(2) = -3.31140032321190070d+00
            xd0(3) = -1.05074794506543001d+00
            t_ref  =  2548779.585876d0
            x_ref(1) =  10052.258863958d0
            x_ref(2) =  -6203.145977492d0
            x_ref(3) =  -1326.936548463d0
            v_ref(1) =  6.649665592005d0
            v_ref(2) =  2.552842024528d0
            v_ref(3) = -0.183283124961d0
         else if (k .eq. 3) then
            cname = 'GEO'
            nrv = 30
            x0(1)  =  2.97933534252579811d+04
            x0(2)  =  2.97933080473972623d+04
            x0(3)  =  5.19991848483362915d+01
            xd0(1) = -2.17411846563367783d+00
            xd0(2) =  2.17718981740005058d+00
            xd0(3) =  3.79991693385625792d-03
            t_ref  =  2584756.577087d0
            x_ref(1) =  29552.994263938d0
            x_ref(2) =  30031.918853145d0
            x_ref(3) =     35.005859981d0
            v_ref(1) = -2.191573253825d0
            v_ref(2) =  2.159575720257d0
            v_ref(3) =  0.005787203555d0
         else
            cname = 'Molniya'
            nrv = 60
            x0(1)  = -2.50126603773767056d+03
            x0(2)  = -5.58618709407039660d+03
            x0(3)  = -4.99491285794044506d+03
            xd0(1) =  1.82220058863343337d+00
            xd0(2) = -8.32851073583431045d+00
            xd0(3) =  3.63885049114730519d+00
            t_ref  =  2592144.117065d0
            x_ref(1) = -3105.577683284d0
            x_ref(2) = -4024.651327773d0
            x_ref(3) = -5530.810778673d0
            v_ref(1) =  0.728804147227d0
            v_ref(2) = -9.059891070650d0
            v_ref(3) =  2.916337456805d0
         end if
         if (k .eq. 4) then
            cname = 'zonal only'
            n_force(2) = 0
            n_force(3) = 0
            dlim = 2.d0
            t_ref  =  2592183.223938d0
            x_ref(1) = -3080.140605095d0
            x_ref(2) = -3960.725697859d0
            x_ref(3) = -5523.243931666d0
            v_ref(1) =  0.747525031937d0
            v_ref(2) = -9.106802724955d0
            v_ref(3) =  2.887487688859d0
         end if

         call propagate_ks(
     &      x0, xd0, cal0,
     &      nrv, 144, 1.d-15,
     &      n_force, 20, 2, 3,
     &      50.d0, 0, 7.2921150d-5, 3.35281066d-3, 1.d0,
     &      1.2d0, 0.01d0, 0, 1,
     &      4.56d-6, 1.32712440018d11, 4.902801076d3,
     &      ALT_atm, DEN_atm, SCH_atm, ndim_atm,
     &      max_pts, idump,
     &      traj_jd, traj_x, traj_xd,
     &      exit_code)

c        elapsed time of the last point (a double Julian date
c        resolves 40 microseconds, 0.4 m at perigee)
         dt = (traj_jd(idump) - traj_jd(1))*86400.d0 - t_ref
         drs = 0.d0
         do i = 1,3
            drs = drs + (traj_x(i,idump) - x_ref(i)
     &                   - v_ref(i)*dt)**2
         end do
         drs = 1.d3*dsqrt(drs)
         if (exit_code .eq. 0 .and. idump .eq. nrv+1 .and.
     &       drs .lt. dlim) then
            write(*,'(A,I2,3A,F8.2,A)') '  [PASS]  T', 12+k, ' ',
     &         cname, ' 30 d vs Cartesian: |dr| =', drs, ' m'
            npass = npass + 1
         else
            write(*,'(A,I2,3A,F12.2,A)') '  [FAIL]  T', 12+k, ' ',
     &         cname, ' 30 d vs Cartesian: |dr| =', drs, ' m'
            nfail = nfail + 1
         end if
      end do

c     ==============================================================
c     Summary
c     ==============================================================
      write(*,*) ''
      write(*,*) '=============================================='
      write(*,200) npass + nfail, npass, nfail
 200  format(' Total: ',i3,'   Passed: ',i3,'   Failed: ',i3)
      write(*,*) '=============================================='

      if (nfail .gt. 0) stop 1
      stop

 900  write(*,*) 'ERROR: cannot open input/ATM.DAT'
      stop 1
      end
