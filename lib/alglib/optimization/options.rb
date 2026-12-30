# frozen_string_literal: true

module Alglib
  OptimizationDiagnostics = Struct.new(:report, :test0, :test1)

  def self.difference_formula_code(formula, five_point: false)
    return 5 if five_point && formula == :five_point

    { forward: 2, central: 3 }.fetch(formula) { raise ArgumentError, 'unknown difference formula' }
  end
  private_class_method :difference_formula_code

  def self.cg_method_code(method)
    { auto: -1, dai_yuan: 0, hybrid: 1 }.fetch(method) { raise ArgumentError, 'unknown CG method' }
  end
  private_class_method :cg_method_code

  def self.set_scale(prefix, state, scale, size)
    return if scale.nil?

    values = Arguments.vector!(scale, 'scale', size: size)
    raise ArgumentError, 'scale must not contain zeros' if values.any?(&:zero?)

    Raw.public_send("#{prefix}setscale", state, values)
  end

  def self.set_preconditioner(prefix, state, preconditioner, size)
    case preconditioner
    when nil then return
    when :default then Raw.public_send("#{prefix}setprecdefault", state)
    when :scale then Raw.public_send("#{prefix}setprecscale", state)
    when Array
      if prefix == :minlbfgs && preconditioner.first.is_a?(Array)
        factor = Arguments.matrix!(preconditioner, 'upper Cholesky factor', rows: size, columns: size)
        Raw.minlbfgssetpreccholesky(state, factor, true)
      else
        diagonal = Arguments.vector!(preconditioner, 'preconditioner', size: size)
        raise ArgumentError, 'preconditioner must be positive' unless diagonal.all?(&:positive?)

        Raw.public_send("#{prefix}setprecdiag", state, diagonal)
      end
    else raise ArgumentError, 'unknown preconditioner'
    end
  end

  def self.progress_callback(prefix, state, progress)
    return if progress.nil?
    raise ArgumentError, 'progress must be callable' unless progress.respond_to?(:call)

    Raw.public_send("#{prefix}setxrep", state, true)
    cancel = "#{prefix}requesttermination"
    return progress unless Raw.respond_to?(cancel)

    lambda do |*args|
      Raw.public_send(cancel, state) if progress.call(*args) == :stop
    end
  end

  # OptGuard must be enabled before optimization and read after the solver stops.
  def self.checked_optimization(prefix, state, numerical, gradient_step, smoothness)
    Arguments.boolean!(smoothness, 'check_smoothness')
    return yield if gradient_step.nil? && !smoothness

    unless gradient_step.nil?
      raise ArgumentError, 'gradient checking requires analytic derivatives' if numerical

      Raw.public_send("#{prefix}optguardgradient", state, Arguments.positive!(gradient_step, 'check_gradient'))
    end
    Raw.public_send("#{prefix}optguardsmoothness", state) if smoothness
    result = yield
    report = Raw.public_send("#{prefix}optguardresults", state)
    if smoothness
      test0 = Raw.public_send("#{prefix}optguardnonc1test0results", state)
      test1 = Raw.public_send("#{prefix}optguardnonc1test1results", state)
    end
    result << OptimizationDiagnostics.new(report, test0, test1)
  end

  def self.run_scalar_solver(prefix, state, initial, conditions, objective, progress, numerical,
                             scale:, preconditioner:, max_step:, check_gradient:, check_smoothness:)
    set_scale(prefix, state, scale, initial.size)
    set_preconditioner(prefix, state, preconditioner, initial.size)
    Raw.public_send("#{prefix}setstpmax", state, Arguments.nonnegative!(max_step, 'max_step')) unless max_step.nil?
    Raw.public_send("#{prefix}setcond", state, *conditions)
    callback = progress_callback(prefix, state, progress)
    checked_optimization(prefix, state, numerical, check_gradient, check_smoothness) do
      Raw.public_send("#{prefix}optimize", state, objective, callback)
      solver_result(*Raw.public_send("#{prefix}results", state))
    end
  end
  private_class_method :set_scale, :set_preconditioner, :progress_callback, :checked_optimization, :run_scalar_solver
end
