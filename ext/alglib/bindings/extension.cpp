#include "bindings.hpp"
#include "ap.h"

namespace ruby_alglib
{
void bind_array_input(Rice::Module alglib_module);
void bind_xdebug(Rice::Module raw);

void bind_sparse_matrix(Rice::Module raw);
void bind_condition_numbers(Rice::Module raw);
void bind_dense_matrix(Rice::Module raw);
void bind_dense_solvers(Rice::Module raw);
void bind_orthogonal_reductions(Rice::Module raw);
void bind_singular_values(Rice::Module raw);
void bind_bidiagonal_reduction(Rice::Module raw);
void bind_eigenvalues(Rice::Module raw);
void bind_eigen_subspace(Rice::Module raw);
void bind_matrix_blocks(Rice::Module raw);
void bind_matrix_products(Rice::Module raw);
void bind_matrix_updates(Rice::Module raw);
void bind_triangular_blocks(Rice::Module raw);
void bind_matrix_generators(Rice::Module raw);
void bind_sparse_arithmetic(Rice::Module raw);
void bind_sparse_factorization(Rice::Module raw);
void bind_sparse_direct_solvers(Rice::Module raw);
void bind_sparse_iterative_solvers(Rice::Module raw);
void bind_sparse_krylov_solvers(Rice::Module raw);
void bind_norm_estimator(Rice::Module raw);

void bind_pca(Rice::Module raw);
void bind_fisher_discriminant(Rice::Module raw);
void bind_clustering(Rice::Module raw);
void bind_k_nearest_neighbors(Rice::Module raw);
void bind_decision_forest(Rice::Module raw);
void bind_decision_forest_builder(Rice::Module raw);
void bind_linear_regression(Rice::Module raw);
void bind_multinomial_logit(Rice::Module raw);
void bind_decision_splits(Rice::Module raw);
void bind_time_series_filters(Rice::Module raw);
void bind_markov_chain(Rice::Module raw);
void bind_neural_network(Rice::Module raw);
void bind_neural_network_ensemble(Rice::Module raw);
void bind_neural_network_ensemble_training(Rice::Module raw);
void bind_neural_network_trainer(Rice::Module raw);
void bind_neural_network_training(Rice::Module raw);
void bind_neural_network_derivatives(Rice::Module raw);
void bind_neural_network_errors(Rice::Module raw);
void bind_singular_spectrum_analysis(Rice::Module raw);

void bind_ode_solver(Rice::Module raw);

void bind_transform_buffers(Rice::Module raw);
void bind_fourier_and_hartley(Rice::Module raw);
void bind_convolution_and_correlation(Rice::Module raw);

void bind_adaptive_quadrature(Rice::Module raw);
void bind_gauss_quadrature(Rice::Module raw);

void bind_barycentric(Rice::Module raw);
void bind_spline_1d(Rice::Module raw);
void bind_spline_2d(Rice::Module raw);
void bind_spline_2d_boundaries(Rice::Module raw);
void bind_spline_2d_fitting(Rice::Module raw);
void bind_spline_3d(Rice::Module raw);
void bind_inverse_distance_weighting(Rice::Module raw);
void bind_rbf_model(Rice::Module raw);
void bind_rbf_evaluation(Rice::Module raw);
void bind_rbf_grids(Rice::Module raw);
void bind_parametric_splines(Rice::Module raw);
void bind_curve_simplification(Rice::Module raw);
void bind_linear_least_squares(Rice::Module raw);
void bind_nonlinear_least_squares(Rice::Module raw);
void bind_logistic_fitting(Rice::Module raw);
void bind_sphere_fitting(Rice::Module raw);

void bind_qpx_problem(Rice::Module raw);
void bind_quadratic_program(Rice::Module raw);
void bind_quadratic_program_constraints(Rice::Module raw);
void bind_linear_test_problem(Rice::Module raw);
void bind_linear_program(Rice::Module raw);
void bind_optimization_guard(Rice::Module raw);
void bind_lbfgs(Rice::Module raw);
void bind_multiobjective(Rice::Module raw);
void bind_nonsmooth(Rice::Module raw);
void bind_nonlinear_constraints(Rice::Module raw);
void bind_mixed_integer_nonlinear(Rice::Module raw);
void bind_derivative_free(Rice::Module raw);
void bind_derivative_free_least_squares(Rice::Module raw);
void bind_levenberg_marquardt(Rice::Module raw);
void bind_active_set(Rice::Module raw);
void bind_bleic(Rice::Module raw);
void bind_bound_constrained(Rice::Module raw);
void bind_conjugate_gradient(Rice::Module raw);

void bind_hqrnd(Rice::Module raw);

void bind_polynomial_roots(Rice::Module raw);
void bind_nonlinear_equations(Rice::Module raw);

void bind_kd_tree(Rice::Module raw);

void bind_special_functions(Rice::Module raw);

void bind_descriptive_statistics(Rice::Module raw);
void bind_hypothesis_testing(Rice::Module raw);
void bind_mcmc(Rice::Module raw);
}

extern "C" void Init_native()
{
    using namespace ruby_alglib;

    auto &handlers = Rice::detail::Registries::instance.handlers;
    handlers.set([previous = handlers.handler()] {
        try
        {
            previous();
        }
        catch (const alglib::ap_error &error)
        {
            throw std::runtime_error(error.msg);
        }
    });

    const Rice::Module ruby_module = Rice::define_module("Alglib");
    const Rice::Module raw = Rice::define_module_under(ruby_module, "Raw");
    bind_array_input(ruby_module);
    bind_xdebug(raw);

    bind_sparse_matrix(raw);
    bind_condition_numbers(raw);
    bind_dense_matrix(raw);
    bind_dense_solvers(raw);
    bind_orthogonal_reductions(raw);
    bind_singular_values(raw);
    bind_bidiagonal_reduction(raw);
    bind_eigenvalues(raw);
    bind_eigen_subspace(raw);
    bind_matrix_blocks(raw);
    bind_matrix_products(raw);
    bind_matrix_updates(raw);
    bind_triangular_blocks(raw);
    bind_matrix_generators(raw);
    bind_sparse_arithmetic(raw);
    bind_sparse_factorization(raw);
    bind_sparse_direct_solvers(raw);
    bind_sparse_iterative_solvers(raw);
    bind_sparse_krylov_solvers(raw);
    bind_norm_estimator(raw);

    bind_pca(raw);
    bind_fisher_discriminant(raw);
    bind_clustering(raw);
    bind_k_nearest_neighbors(raw);
    bind_decision_forest(raw);
    bind_decision_forest_builder(raw);
    bind_linear_regression(raw);
    bind_multinomial_logit(raw);
    bind_decision_splits(raw);
    bind_time_series_filters(raw);
    bind_markov_chain(raw);
    bind_neural_network(raw);
    bind_neural_network_ensemble(raw);
    bind_neural_network_ensemble_training(raw);
    bind_neural_network_trainer(raw);
    bind_neural_network_training(raw);
    bind_neural_network_derivatives(raw);
    bind_neural_network_errors(raw);
    bind_singular_spectrum_analysis(raw);

    bind_ode_solver(raw);

    bind_transform_buffers(raw);
    bind_fourier_and_hartley(raw);
    bind_convolution_and_correlation(raw);

    bind_adaptive_quadrature(raw);
    bind_gauss_quadrature(raw);

    bind_barycentric(raw);
    bind_spline_1d(raw);
    bind_spline_2d(raw);
    bind_spline_2d_boundaries(raw);
    bind_spline_2d_fitting(raw);
    bind_spline_3d(raw);
    bind_inverse_distance_weighting(raw);
    bind_rbf_model(raw);
    bind_rbf_evaluation(raw);
    bind_rbf_grids(raw);
    bind_parametric_splines(raw);
    bind_curve_simplification(raw);
    bind_linear_least_squares(raw);
    bind_nonlinear_least_squares(raw);
    bind_logistic_fitting(raw);
    bind_sphere_fitting(raw);

    bind_qpx_problem(raw);
    bind_quadratic_program(raw);
    bind_quadratic_program_constraints(raw);
    bind_linear_test_problem(raw);
    bind_linear_program(raw);
    bind_optimization_guard(raw);
    bind_lbfgs(raw);
    bind_multiobjective(raw);
    bind_nonsmooth(raw);
    bind_nonlinear_constraints(raw);
    bind_mixed_integer_nonlinear(raw);
    bind_derivative_free(raw);
    bind_derivative_free_least_squares(raw);
    bind_levenberg_marquardt(raw);
    bind_active_set(raw);
    bind_bleic(raw);
    bind_bound_constrained(raw);
    bind_conjugate_gradient(raw);

    bind_hqrnd(raw);

    bind_polynomial_roots(raw);
    bind_nonlinear_equations(raw);

    bind_kd_tree(raw);

    bind_special_functions(raw);

    bind_descriptive_statistics(raw);
    bind_hypothesis_testing(raw);
    bind_mcmc(raw);
}
