c     ============================================================
c     orem_opts.F -- run-time analysis switches (issue #45)
c
c     Module variables whose defaults are OREM's validated behaviour.
c     Only analysis drivers change them (scratch_rpe/hindcast_param,
c     optional last config line); app/orem.F and every other caller
c     keep the defaults, so their results are unchanged. Each switch
c     point keeps the original statement as its default branch, so
c     the default build is bit-identical to v1.51.
c
c       iopt_fit_unscaled = 0 : ga_fitness / ga_camp_fitness divide
c                               each apogee residual by 100 before
c                               squaring; ga_optimize / ga_campaign
c                               restore km in rms_opt (default).
c                         = 1 : no /100 -- residuals and rms_opt in
c                               km directly (revision analysis A18(b)).
c       iopt_no_g3_prior  = 0 : orem_run narrows each zone's BN window
c                               with the G3 B* prior
c                               (estimate_bn_bstar_prior) (default).
c                         = 1 : prior skipped; the zone keeps the
c                               carried bn_lo/bn_hi, as the prior's
c                               own fallback does (analysis A10).
c
c     Processes, never threads (orem.F uses SAVE'd arrays), so one
c     process-wide setting is safe.
c     ============================================================
      module orem_opts
      implicit none
      integer :: iopt_fit_unscaled = 0
      integer :: iopt_no_g3_prior = 0
      end module orem_opts
