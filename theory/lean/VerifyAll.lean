import TheoryLean.Foundations
import TheoryLean.CoreC1C3
import TheoryLean.ClaimC4
import TheoryLean.Extensions

/-!
# VerifyAll: Complete Axiom Audit for the `clustered_errors` Lean 4 Verification Suite

Imports all four modules (`Foundations`, `CoreC1C3`, `ClaimC4`, `Extensions`) and invokes
`#print axioms` on every public theorem (120 theorems total: 57 foundation lemmas,
32 Core C1–C3 theorems, 13 Claim C4 theorems, and 18 Extension/Carryover theorems) to
verify zero `sorryAx` and zero custom axioms in the Lean 4 kernel.
-/

open TheoryLean

-- =========================================================================
-- Module 1: Foundations (57 theorems)
-- =========================================================================
#print axioms rat_sq_nonneg
#print axioms rat_inv_nonneg
#print axioms rat_inv_pos
#print axioms rat_div_nonneg
#print axioms rat_div_pos
#print axioms rat_mul_pos
#print axioms rat_mul_ne_zero
#print axioms rat_eq_of_mul_right
#print axioms rat_div_mul_cancel
#print axioms rat_max_eq_left
#print axioms rat_max_eq_right
#print axioms rat_le_max_right
#print axioms rat_le_max_left
#print axioms rat_le_div_iff
#print axioms rat_div_le_iff
#print axioms rat_div_le_div_of_nonneg
#print axioms rat_natCast_nonneg
#print axioms rat_natCast_pos
#print axioms rat_natCast_ne_zero
#print axioms rat_natCast_le
#print axioms rat_natCast_sub_pos
#print axioms rat_vp_le_quarter
#print axioms b2r_sq
#print axioms b2r_mul_one_sub
#print axioms sumN_zero
#print axioms sumN_congr
#print axioms sumN_add
#print axioms sumN_sub
#print axioms sumN_neg
#print axioms sumN_mul_left
#print axioms sumN_mul_right
#print axioms sumN_div
#print axioms sumN_const
#print axioms sumN_swap
#print axioms sumN_nonneg
#print axioms sumN_le_sumN
#print axioms sumN_ite_eq
#print axioms sumN_ite_eq_symm
#print axioms sumN_mul_sumN
#print axioms double_sum_eq_diag_add_offDiag
#print axioms sumN_sq_eq_diag_add_offDiag
#print axioms offDiagSum_zero
#print axioms offDiagSum_one
#print axioms lagrange_identity
#print axioms cauchy_schwarz_sumN
#print axioms sumN_sq_le_card_mul_sum_sq
#print axioms bernExpN_const
#print axioms bernExpN_add
#print axioms bernExpN_sub
#print axioms bernExpN_mul_left
#print axioms binomial_moment1
#print axioms binomial_falling2
#print axioms binomial_falling3
#print axioms binomial_falling4
#print axioms binomial_moment2
#print axioms binomial_moment3
#print axioms binomial_moment4

-- =========================================================================
-- Module 2: CoreC1C3 — Lemma 1 & Propositions 1–3 (32 theorems)
-- =========================================================================
#print axioms lemma1a_score_simplification
#print axioms lemma1a_cr0_minus_hc0_eq_C
#print axioms sumN_centered_zero
#print axioms lemma1b_respondent_anova
#print axioms lemma1b_population_anova
#print axioms prop1a_T11_exact_coeffs
#print axioms prop1a_T10_T01_exact_coeffs
#print axioms offDiagSum_const
#print axioms offDiagSum_add_symm
#print axioms offDiagSum_symm_prod
#print axioms prop1a_full_pair_sum
#print axioms prop1a_B_combination_eq_P_sigma
#print axioms prop1b_coeff_leading_expansion
#print axioms prop1b_remainder_grouping
#print axioms prop1c_const_effect_remainder
#print axioms prop1_bernoulli_pop_score_expectation
#print axioms prop2b_variance_limit_and_convex_comb
#print axioms prop2_aaiw_table2_specialization
#print axioms prop2c_V_q_conservativeness
#print axioms prop3a_respondent_CS_bounds
#print axioms prop3a_global_CS_bounds
#print axioms prop3d_hc2_sub_hc0_nonneg
#print axioms prop3d_alpha_bounds
#print axioms prop3d_resp_lin_nonneg
#print axioms prop3d_Vhc0_add_C_sub_Csharp_nonneg
#print axioms prop3d_V_lin_nonneg
#print axioms prop3d_V_sharp_nonneg
#print axioms prop3a_V_sharp_le_V_q
#print axioms prop3b_balanced_conservativeness
#print axioms prop3d_unequal_J_respondent_identity
#print axioms prop3d_unequal_J_conservativeness
#print axioms prop3d_global_ratio_anticonservative_witness

-- =========================================================================
-- Module 3: ClaimC4 — Proposition 4 & Remark 5 (13 theorems)
-- =========================================================================
#print axioms prop4_ols_normal_eqs
#print axioms prop4d_score_partial_derivatives
#print axioms prop4d_G1_hat_exact
#print axioms prop4d_G0_hat_exact
#print axioms prop4d_GammaD_hat_exact
#print axioms prop4d_psi_hat_un_mean_eq_sigma_hat
#print axioms prop4d_pop_pair_deriv_expectations
#print axioms prop4d_pop_G1_G0_and_balanced_zero
#print axioms prop4d_pop_psi_un_mean
#print axioms prop4c_const_effect_null_var_and_ncp
#print axioms prop4_rem5_round_cov_identity
#print axioms prop4_rem5_respondent_cov_eq_neg_gamma_var
#print axioms prop4_rem5_pythagorean_conservatism

-- =========================================================================
-- Module 4: Extensions — Propositions 6–11 & Remark 7 (18 theorems)
-- =========================================================================
#print axioms prop6a_fc_binary_naive_bias
#print axioms prop6a_fc_continuous_naive_bias
#print axioms prop6b_fc_cross_task_K2_cancel_and_nonneg
#print axioms prop7b_round_varying_sigma_tau
#print axioms prop8a_boundary_dropout_prob
#print axioms prop8a_boundary_dropout_examples
#print axioms prop8b_J2_deterministic_collapse
#print axioms prop8cd_exact_binomial_fe_moments
#print axioms prop8cd_phi_FE_and_var_ratio_props
#print axioms prop8_rem7_stau_J3_polynomial
#print axioms prop8_rem7_stau_J4_polynomial
#print axioms prop8_rem7_sign_flips
#print axioms prop9_cr2_matrix_equivalence
#print axioms prop10a_hajek_unbiased_scale_invariant_and_w2_bias
#print axioms prop10b_weighted_variance_conservativeness
#print axioms prop11a_additive_carryover_invariance
#print axioms prop11b_zero_init_carryover_exact
#print axioms prop11bc_stationary_and_nonadjacent_exact
