#pragma once

#include <rice/rice.hpp>

namespace ruby_alglib
{
void bind_adaptive_quadrature(Rice::Module raw);
void bind_barycentric(Rice::Module raw);
void bind_bidiagonal_reduction(Rice::Module raw);
void bind_clustering(Rice::Module raw);
void bind_condition_numbers(Rice::Module raw);
void bind_curve_simplification(Rice::Module raw);
void bind_dense_matrix(Rice::Module raw);
void bind_decision_splits(Rice::Module raw);
void bind_dense_solvers(Rice::Module raw);
void bind_descriptive_statistics(Rice::Module raw);
void bind_eigenvalues(Rice::Module raw);
void bind_eigen_subspace(Rice::Module raw);
void bind_fast_transforms(Rice::Module raw);
void bind_fisher_discriminant(Rice::Module raw);
void bind_gauss_quadrature(Rice::Module raw);
void bind_hqrnd(Rice::Module raw);
void bind_hypothesis_testing(Rice::Module raw);
void bind_inverse_distance_weighting(Rice::Module raw);
void bind_kd_tree(Rice::Module raw);
void bind_k_nearest_neighbors(Rice::Module raw);
void bind_decision_forest(Rice::Module raw);
void bind_decision_forest_builder(Rice::Module raw);
void bind_lbfgs(Rice::Module raw);
void bind_linear_least_squares(Rice::Module raw);
void bind_linear_regression(Rice::Module raw);
void bind_logistic_fitting(Rice::Module raw);
void bind_matrix_blocks(Rice::Module raw);
void bind_matrix_generators(Rice::Module raw);
void bind_matrix_products(Rice::Module raw);
void bind_matrix_updates(Rice::Module raw);
void bind_mcmc(Rice::Module raw);
void bind_multinomial_logit(Rice::Module raw);
void bind_nonlinear_equations(Rice::Module raw);
void bind_nonlinear_least_squares(Rice::Module raw);
void bind_norm_estimator(Rice::Module raw);
void bind_ode_solver(Rice::Module raw);
void bind_orthogonal_reductions(Rice::Module raw);
void bind_parametric_splines(Rice::Module raw);
void bind_pca(Rice::Module raw);
void bind_polynomial_roots(Rice::Module raw);
void bind_rbf_evaluation(Rice::Module raw);
void bind_rbf_grids(Rice::Module raw);
void bind_rbf_model(Rice::Module raw);
void bind_singular_values(Rice::Module raw);
void bind_sparse_arithmetic(Rice::Module raw);
void bind_sparse_direct_solvers(Rice::Module raw);
void bind_sparse_factorization(Rice::Module raw);
void bind_sparse_iterative_solvers(Rice::Module raw);
void bind_sparse_krylov_solvers(Rice::Module raw);
void bind_sparse_matrix(Rice::Module raw);
void bind_special_functions(Rice::Module raw);
void bind_sphere_fitting(Rice::Module raw);
void bind_spline_1d(Rice::Module raw);
void bind_spline_2d(Rice::Module raw);
void bind_spline_2d_boundaries(Rice::Module raw);
void bind_spline_2d_fitting(Rice::Module raw);
void bind_spline_3d(Rice::Module raw);
void bind_time_series_filters(Rice::Module raw);
void bind_markov_chain(Rice::Module raw);
void bind_singular_spectrum_analysis(Rice::Module raw);
void bind_triangular_blocks(Rice::Module raw);
void bind_xdebug(Rice::Module raw);
}
