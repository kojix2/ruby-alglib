# frozen_string_literal: true

module AlglibUpstreamFixes
  SYNCHRONIZATION = <<~CPP.freeze
    #include <algorithm>
    #include <mutex>
    namespace
    {
    std::mutex native_state_mutex;

    template <typename State, typename Value>
    void native_state_store(State &state, Value value)
    {
        const std::lock_guard<std::mutex> lock(native_state_mutex);
        state = value;
    }

    template <typename State>
    State native_state_load(const State &state)
    {
        const std::lock_guard<std::mutex> lock(native_state_mutex);
        return state;
    }
    }
  CPP

  IDW_ACCUMULATOR = <<~CPP.freeze
    namespace
    {
    void idw_progress_add(double &progress, double amount)
    {
        const std::lock_guard<std::mutex> lock(native_state_mutex);
        progress = std::clamp(progress + amount, 0.0, 1.0);
    }
    }
  CPP

  FOREST_ACCUMULATOR = <<~CPP.freeze
    namespace
    {
    template <typename State>
    void native_state_add(State &state, State value)
    {
        const std::lock_guard<std::mutex> lock(native_state_mutex);
        state += value;
    }
    }
  CPP

  def self.apply(sources, upstream, version)
    return unless version == '4.08.0'

    # The Gaussian MCMC move permits one independent walker, but its loop
    # asserts a minimum of two even though it handles a one-walker group.
    assertion = 'ae_assert(state->popwidth>=2, "MCMC: integrity check 238039 failed", _state);'
    replacement = 'ae_assert(state->popwidth>=2||(state->proposalkind==4&&state->popwidth==1), ' \
                  '"MCMC: integrity check 238039 failed", _state);'
    correct(sources, upstream, 'statistics.cpp', { assertion => [replacement, 1] })

    # These routines document cross-thread access to fitting status. Protect
    # the native progress and termination fields while the VM lock is released.
    correct(sources, upstream, 'interpolation.cpp', interpolation_changes, SYNCHRONIZATION + IDW_ACCUMULATOR)
    correct(sources, upstream, 'dataanalysis.cpp', forest_changes.merge(neural_network_changes),
            SYNCHRONIZATION + FOREST_ACCUMULATOR)
    correct(sources, upstream, 'optimization.cpp', quadratic_program_changes.merge(differential_evolution_changes))
    correct(sources, upstream, 'minlp.cpp', integer_program_changes)
    correct(sources, upstream, 'integration.cpp', adaptive_quadrature_changes)
    correct(sources, upstream, 'diffequations.cpp', ode_changes)
    correct(sources, upstream, 'alglibinternal.cpp', precise_dot_product_changes, "#include <limits>\n")
    correct(sources, upstream, 'ap.cpp', finite_vector_changes.merge(cpu_cache_changes), "#include <atomic>\n")
    correct(sources, upstream, 'solvers.cpp', least_squares_changes.merge(lsqr_thread_changes), SYNCHRONIZATION)
  end

  def self.correct(sources, upstream, filename, changes, prefix = '')
    original = File.join(upstream, filename)
    source = File.binread(original)
    changes.each do |old, (replacement, count)|
      abort "Could not locate the expected ALGLIB 4.08.0 code in #{filename}" unless source.scan(old).size == count

      source.gsub!(old, replacement)
    end

    corrected = File.expand_path("alglib_#{filename}")
    patched = prefix + source
    File.binwrite(corrected, patched) unless File.file?(corrected) && File.binread(corrected) == patched
    sources[sources.index(original)] = corrected
  end

  def self.interpolation_changes
    {
      'state->mprogress = (double)(0);' => ['native_state_store(state->mprogress, 0.0);', 2],
      'state->mprogress = 1.0;' => ['native_state_store(state->mprogress, 1.0);', 4],
      'result = s->mprogress;' => ['result = native_state_load(s->mprogress);', 1],
      'rthreadunsafeset(&state->mprogress, boundval(rthreadunsafeget(&state->mprogress, _state)+localprogress, (double)(0), (double)(1), _state), _state);' =>
        ['idw_progress_add(state->mprogress, localprogress);', 1],
      '*progress10000 = 0;' => ['native_state_store(*progress10000, 0);', 2],
      '*progress10000 = 10000;' => ['native_state_store(*progress10000, 10000);', 8],
      '*progress10000 = ae_round(rprogress, _state);' => ['native_state_store(*progress10000, ae_round(rprogress, _state));', 1],
      's->progress10000 = 0;' => ['native_state_store(s->progress10000, 0);', 2],
      's->terminationrequest = ae_false;' => ['native_state_store(s->terminationrequest, ae_false);', 2],
      's->terminationrequest = ae_true;' => ['native_state_store(s->terminationrequest, ae_true);', 1],
      'if( *terminationrequest )' => ['if( native_state_load(*terminationrequest) )', 2],
      'result = (double)s->progress10000/(double)10000;' => ['result = (double)native_state_load(s->progress10000)/(double)10000;', 1]
    }
  end

  def self.forest_changes
    {
      's->rdfprogress = 0;' => ['native_state_store(s->rdfprogress, 0);', 2],
      's->rdftotal = 1;' => ['native_state_store(s->rdftotal, 1);', 1],
      's->rdftotal = ntrees*npoints;' => ['native_state_store(s->rdftotal, ntrees*npoints);', 1],
      's->rdftotal = s->rdftotal+ntrees*npoints;' => ['native_state_add(s->rdftotal, ntrees*npoints);', 1],
      's->rdfprogress = s->rdftotal;' => ['native_state_store(s->rdfprogress, native_state_load(s->rdftotal));', 1],
      'threadunsafeincby(&s->rdfprogress, npoints, _state);' => ['native_state_add(s->rdfprogress, npoints);', 1],
      'threadunsafeincby(&s->rdfprogress, ntrees, _state);' => ['native_state_add(s->rdfprogress, ntrees);', 1],
      'result = (double)s->rdfprogress/ae_maxreal((double)(s->rdftotal), (double)(1), _state);' =>
        ['result = (double)native_state_load(s->rdfprogress)/ae_maxreal((double)native_state_load(s->rdftotal), (double)(1), _state);', 1]
    }
  end

  def self.neural_network_changes
    # An activation record stores -5 for linear activation. Zero represents
    # a summation record with a different layout.
    set_activation = 'network->structinfo.ptr.p_int[activationoffset+0] = fkind;'
    linear_activation = <<~CPP.strip
      ae_assert(fkind>=-5&&(fkind==-5||fkind>=0), "MLPSetNeuronInfo: invalid activation kind", _state);
              network->structinfo.ptr.p_int[activationoffset+0] = fkind==0 ? -5 : fkind;
    CPP
    linear_preprocessing = " * Linear outputs\r\n             */\r\n            if( ntype==0 )"
    weighted_target = 'ae_v_moved(&dy.ptr.p_double[0], 1, &xy->ptr.pp_double[i][nin], 1, ae_v_len(0,nout-1), v);'
    {
      set_activation => [linear_activation, 1],
      linear_preprocessing => [linear_preprocessing.sub('ntype==0', 'ntype==0||ntype==-5'), 4],
      # Out-of-bag predictions are averaged. Observed targets retain their original scale.
      weighted_target => [weighted_target.sub('ae_v_moved', 'ae_v_move').sub(', v);', ');'), 1]
    }
  end

  def self.quadratic_program_changes
    # QP solvers return X in original coordinates. The objective uses X-Origin.
    cqm = 'state->repf = cqmeval(&state->a, &state->xs, _state);'
    sparse = 'state->repf = 0.5*sparsevsmv(&state->sparsea, state->sparseaupper, &state->xs, _state);'
    linear = 'state->repf = state->repf+rdotv(n, &state->b, &state->xs, _state);'
    report = "if( state->repterminationtype>0 )\r\n        {\r\n            if( state->akind==0 )\r\n            {\r\n                #{cqm}"
    centered = "rcopyallocv(n, &state->xs, &modxs, _state);\r\n" \
               '            ae_v_sub(modxs.ptr.p_double, 1, state->xorigin.ptr.p_double, 1, n);'
    {
      report => [report.sub('if( state->akind==0 )', "#{centered}\r\n            if( state->akind==0 )"), 5],
      cqm => [cqm.sub('&state->xs', '&modxs'), 5],
      sparse => [sparse.sub('&state->xs', '&modxs'), 5],
      linear => [linear.sub('&state->xs', '&modxs'), 5]
    }
  end

  def self.differential_evolution_changes
    # GDEMO receives the termination flag but does not check it.
    stop = "if( userterminationneeded )\r\n    {\r\n        state->repterminationtype = 8;\r\n        goto lbl_9;\r\n    }\r\n    "
    before_iteration = "lbl_7:\r\n    if( iteridx>state->epochscnt-1 )"
    before_update = "lbl_2:\r\n    for(i=0; i<=state->offspring.cnt-1; i++)"
    after_report = "lbl_3:\r\n    state->repiterationscount = state->repiterationscount+1;\r\n" \
                   '    if( (state->stoponsmallf&&m==1)'
    {
      before_iteration => [before_iteration.sub('if( iteridx', "#{stop}if( iteridx"), 1],
      before_update => [before_update.sub('for(i=0', "#{stop}for(i=0"), 1],
      after_report => [after_report.sub('if( (state->stoponsmallf', "#{stop}if( (state->stoponsmallf"), 1]
    }
  end

  def self.integer_program_changes
    # Count completed evaluations returned through reverse communication.
    resume = "lbl_1:\r\nlbl_9:\r\nlbl_6:\r\n    "
    counted = resume.sub("lbl_1:\r\n", "lbl_1:\r\n    repnfevinternal += subsolver->nlpsubsolver.rcommv2.querysize;\r\n")
    { resume => [counted, 1] }
  end

  def self.adaptive_quadrature_changes
    # A nonfinite error estimate prevents the adaptive stopping condition from succeeding.
    stop_test = 'if( ae_fp_less_eq(state->sumerr,state->eps*state->sumabs)||state->heapused>=autogk_maxsubintervals )'
    invalid_estimate = <<~CPP.strip
      if( !ae_isfinite(state->sumerr, _state)||!ae_isfinite(state->sumabs, _state) )
          {
              state->info = -8;
              state->r = 0.0;
              return ae_false;
          }
    CPP
    # Both halves of a singular integral must propagate their subintegrator's failure.
    count_intervals = 'state->nintervals = state->nintervals+state->internalstate.heapused;'
    propagate_failure = <<~CPP.strip
      if( state->internalstate.info<0 )
          {
              state->terminationtype = state->internalstate.info;
              state->v = 0.0;
              return ae_false;
          }
    CPP
    request = 'state->needf = ae_true;'
    invalid_request = <<~CPP.strip
      if( !ae_isfinite(state->x, _state)||!ae_isfinite(state->xminusa, _state)||!ae_isfinite(state->bminusx, _state) )
          {
              state->terminationtype = -8;
              state->v = 0.0;
              return ae_false;
          }
    CPP
    {
      stop_test => ["#{invalid_estimate}\r\n    #{stop_test}", 1],
      count_intervals => ["#{count_intervals}\r\n    #{propagate_failure}", 2],
      request => ["#{invalid_request}\r\n    #{request}", 3]
    }
  end

  def self.ode_changes
    # Check each requested stage and the final error estimate before accepting the step.
    request = 'state->needdy = ae_true;'
    invalid_stage = <<~CPP.strip
      if( !ae_isfinite(state->x, _state)||!isfinitevector(&state->y, n, _state) )
          {
              state->repterminationtype = -8;
              return ae_false;
          }
    CPP
    estimate = "lbl_10:\r\n    \r\n    /*\r\n     * estimate error"
    invalid_candidate = <<~CPP.strip
      if( !isfinitevector(&state->yn, n, _state)||!isfinitevector(&state->yns, n, _state) )
          {
              state->repterminationtype = -8;
              return ae_false;
          }
    CPP
    next_step = 'if( ae_fp_less_eq(maxgrowpow*err,state->eps) )'
    invalid_error = <<~CPP.strip
      if( !ae_isfinite(err, _state) )
          {
              state->repterminationtype = -8;
              return ae_false;
          }
    CPP
    {
      request => ["#{invalid_stage}\r\n    #{request}", 1],
      estimate => [estimate.sub("lbl_10:\r\n", "lbl_10:\r\n    #{invalid_candidate}\r\n"), 1],
      next_step => ["#{invalid_error}\r\n    #{next_step}", 1],
      'rep->nfev = 0;' => ['rep->nfev = state->repterminationtype==-8 ? state->repnfev : 0;', 1]
    }
  end

  def self.precise_dot_product_changes
    # An overflowing product must skip exponent and integer conversion. At the top of
    # the double range, the inverse of the internal scaling factor can overflow too.
    maximum = 'mx = ae_maxreal(mx, ae_fabs(v, _state), _state);'
    scale = "k = ae_round(ae_log(mx, _state)/ln2, _state);\r\n" \
            "    s = xblas_xfastpow((double)(2), -k, _state);\r\n" \
            '    if( !ae_isfinite(s, _state) )'
    safe_scale = <<~CPP.strip
      s = 0.0;
          if( ae_isfinite(mx, _state)&&ae_fp_less(mx,(std::numeric_limits<double>::max)()/2) )
          {
              k = ae_round(ae_log(mx, _state)/ln2, _state);
              s = xblas_xfastpow((double)(2), -k, _state);
          }
          if( !ae_isfinite(s, _state)||ae_fp_eq(s,0.0) )
    CPP
    {
      maximum => ["mx = ae_isfinite(v, _state) ? ae_maxreal(mx, ae_fabs(v, _state), _state) : _state->v_posinf;", 5],
      scale => [safe_scale, 1]
    }
  end

  def self.finite_vector_changes
    # The fast finiteness probe adds values. Retry individually if that sum overflows.
    fast_check = "v = (double)1+0.01*v+x->ptr.p_double[i];\r\n    }\r\n" \
                 "    result = ae_isfinite(v, _state);\r\n    return result;"
    tail = <<~CPP.strip
      if( ae_isfinite(v, _state) ) return ae_true;
          for(i=0; i<=n-1; i++)
          {
              if( !ae_isfinite(x->ptr.p_double[i], _state) ) return ae_false;
          }
          return ae_true;
    CPP
    { fast_check => [fast_check.sub("result = ae_isfinite(v, _state);\r\n    return result;", tail), 1] }
  end

  def self.least_squares_changes
    # An overflowing singular value must not be treated as a zero-rank matrix.
    zero_matrix = 'zeroa = ae_fp_eq(sv.ptr.p_double[0],(double)(0));'
    checked = <<~CPP.strip
      if( !svdfailed&&!isfinitevector(&sv, ae_minint(nrows,ncols,_state), _state) )
          {
              rep->terminationtype = -8;
              rep->n = ncols;
              ae_frame_leave(_state);
              return;
          }
          zeroa = !svdfailed&&ae_fp_eq(sv.ptr.p_double[0],(double)(0));
    CPP
    { zero_matrix => [checked, 1] }
  end

  def self.cpu_cache_changes
    {
      'static volatile ae_int_t _ae_cpuid_cached = 0;' => ['static std::atomic<ae_int_t> _ae_cpuid_cached{0};', 1],
      'cached = _ae_cpuid_cached;' => ['cached = _ae_cpuid_cached.load(std::memory_order_relaxed);', 1],
      '_ae_cpuid_cached = result;' => ['_ae_cpuid_cached.store(result, std::memory_order_relaxed);', 1]
    }
  end

  def self.lsqr_thread_changes
    # Progress and cancellation are called from Ruby while the native solve runs without the GVL.
    reset = "state->userterminationneeded = ae_false;\r\n    state->running = ae_true;\r\n" \
            "    state->repnmv = 0;\r\n    state->repiterationscount = 0;"
    step = "* At I-th step State.RepIterationsCount=I.\r\n     */\r\n" \
           '    state->repiterationscount = state->repiterationscount+1;'
    restart = "linlsqr_clearrfields(state, _state);\r\n    state->repiterationscount = 0;"
    request = "void linlsqrrequesttermination(linlsqrstate* state, ae_state *_state)\r\n{\r\n\r\n\r\n" \
              '    state->userterminationneeded = ae_true;'
    terminate = "if( state->userterminationneeded )\r\n    {\r\n        \r\n        /*\r\n" \
                "         * User requested termination\r\n         */\r\n        state->running = ae_false;"
    reset_count = 'native_state_store(state->repiterationscount, 0);'
    {
      reset => [reset.sub('state->userterminationneeded = ae_false;',
                          'native_state_store(state->userterminationneeded, ae_false);')
                     .sub('state->repiterationscount = 0;', reset_count), 1],
      step => [step.sub('state->repiterationscount = state->repiterationscount+1;',
                        'native_state_store(state->repiterationscount, state->repiterationscount+1);'), 1],
      restart => [restart.sub('state->repiterationscount = 0;', reset_count), 1],
      'result = s->repiterationscount;' => ['result = native_state_load(s->repiterationscount);', 1],
      request => [request.sub('state->userterminationneeded = ae_true;',
                              'native_state_store(state->userterminationneeded, ae_true);'), 1],
      terminate => [terminate.sub('if( state->userterminationneeded )',
                                  'if( native_state_load(state->userterminationneeded) )'), 1]
    }
  end
end
