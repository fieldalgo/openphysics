# macOS와 Windows 시험 결과

[English](../../../../validation/platform-tests.md) | **한국어**

[문서 홈](../index.md) · [검증과 벤치마크](index.md)

주간 보고 전용 실행(`.github/workflows/platform-tests.yml`)은 non-slow 소스 시험을 macOS 15(arm64, Apple Accelerate 위의
NumPy)와 Windows Server 2022(OpenBLAS)에서 돌립니다. 아래 시험은 Linux에서는 성립하고 그곳에서는 성립하지 않습니다(main
f6058b4a47, 2027-01-01 실행과 그 뒤의 확인 기준). 모두 등록 기준을 그대로 두었습니다: 넓힌 것은 없고, 여기의 실패는 실패로
남습니다. 실행의 요약은 이 쪽에 있는 실패와 새 실패를 나누어 이름을 댑니다.

## 플랫폼의 반올림

제품의 답은 두 플랫폼에서 맞습니다. 시험의 한계가 다른 BLAS, LAPACK, SuperLU 빌드의 반올림(Accelerate의 dgemm, dgesv,
dsyevd와 그 위의 SuperLU 분해는 달리 반올림함)에 여유를 두지 않거나, 마지막 비트를 비교합니다.

| 시험 | 플랫폼 | 등록 기준 | 그곳에서 잰 값 | Linux | 판정 |
|---|---|---|---|---|---|
| `tests/galerkin/test_transient_heat_relaxes_to_ambient.py::test_a_body_cooled_to_its_ambient_runs_through` | macOS | step imbalance within 4 eps of the balance's own summands | 6.8 eps at step 48 (2.4e5 s) | 0.39 eps | 등록, 미충족 (macOS) |
| `tests/galerkin/test_transient_heat_relaxes_to_ambient.py::test_short_steps_after_the_body_has_relaxed_run_through` | macOS | the same run, then 20 short steps | stops at step 48, as above | passes | 등록, 미충족 (macOS) |
| `tests/galerkin/test_state_space_structure3d.py::test_d2_the_static_response_is_that_of_the_full_model` | macOS | max relative difference <= 1e-9 (kappa eps = 8.9e-9, kappa = 4.0e7) | 2.39e-9 | 2.85e-10 | 등록, 미충족 (macOS) |
| `tests/galerkin/test_magnetostatics3d_nonlinear.py::test_linear_curve_one_iteration_and_stage_one_linkage` | macOS | two direct solves agree to 1e-12 | 1.29e-12 | 6.2e-13 | 등록, 미충족 (macOS) |
| `tests/galerkin/test_stokes_direct_acceptance.py::test_a_long_thin_channel` | macOS | error <= 1e-15 r + 1e-12 (1.0e-9 at r = 1e6) | 1.07e-9 and 1.72e-9 | 0.7e-10 to 2.1e-10 | 등록, 미충족 (macOS) |
| `tests/galerkin/test_substructuring3d.py::test_sound_parts_are_not_refused` | macOS | rigid mass ratios 1 to rtol 1e-6 | 1.5e-6 | 8.2e-7 | 등록, 미충족 (macOS) |
| `tests/galerkin/test_static_rounding3d.py::test_a_small_part_is_judged_by_its_own_strain` | macOS | the unrefined error >= 1e-2 (the case shown) | 9.96e-3 | 6.1e-2 | 등록, 미충족 (macOS) |
| `tests/galerkin/test_plate_shell_rounding.py::test_very_thin_plates_deflect_as_thin_ones_do` | macOS | rounding estimate <= 1e-10 | 1.35e-10 | 5.1e-11 | 등록, 미충족 (macOS) |
| `tests/galerkin/test_electrostatic_actuation.py::test_b9_units` | macOS | unit-scaled path within 1e-9 of the largest | 1.07e-9 | 4.6e-11 | 등록, 미충족 (macOS) |
| `tests/galerkin/test_transient_buoyant_flow.py::test_kelvin_m_a_slow_phase_at_a_few_eps_is_no_rounding_stop` | macOS | error <= 5 eps 300 / 3e-12 (0.111) | 0.192 | within | 등록, 미충족 (macOS) |
| `tests/galerkin/test_axisymmetric_tm0_lowfreq.py::test_l1_static_field_on_the_axis_patch` | macOS | field within 2 (kl)^2 + 1e-8 of (0, -1) | 2.03e-8: the held values differ from their gradient lift by a few ulp, which the curl part scales by 1/omega^2 | 3.6e-15: there they agree; 1 ulp of difference gives 6.7e-9 at 1 Hz and 9.4e-5 at 0.01 Hz | 등록, 미충족 (macOS) |
| `tests/galerkin/test_amg_cycle.py::test_a_scalar_cycle_smooths_its_one_by_one_blocks_bit_for_bit` | macOS | the sweep equals PyAMG's bit for bit | last bits differ | equal | 등록, 미충족 (macOS) |
| `tests/galerkin/test_amg_cycle.py::test_the_scalar_sweep_is_used_whatever_the_index_type` | macOS | the same | last bits differ | equal | 등록, 미충족 (macOS) |
| `tests/galerkin/test_amg_cycle.py::test_the_heat_and_elastic_preconditioners_use_the_cycle` | macOS | the same | last bits differ | equal | 등록, 미충족 (macOS) |
| `tests/simcase/test_thermoelectric_physmat_sigma.py::test_e1_copper_at_450_k` | macOS | physmat's copper sigma at 450 K is 36416605.97232337 S/m | 36416605.97232338 | 36416605.97232337 | 등록, 미충족 (macOS) |
| `tests/galerkin/test_semiconductor_small_signal.py::test_gate_2_the_adjoint_scale_against_the_harmonic_one` | Windows | scale ratio <= 1.5 | 1.5297 | 1.498 | 등록, 미충족 (Windows) |
| `tests/galerkin/test_state_space_structure3d.py::test_r1_a_model_that_rounding_has_taken_over_is_refused` | Windows | at 1 MPa the model is built with an error estimate below 10 | refused at 24.4 | below 10 | 등록, 미충족 (Windows) |
| `tests/simcase/test_studio_frame.py::test_f7_the_record_fixtures_hold` | Windows | beam_modes' frequencies within the fixture's tolerance | 1.07e-9 apart | within | 등록, 미충족 (Windows) |
| `tests/simcase/test_studio_shell.py::test_p2_p_the_route_is_simcase_run_and_its_record_the_result` | macOS | the route within 20 s | 21.7 s | within | 등록, 미충족 (macOS) |

축 패치(`test_l1_static_field_on_the_axis_patch`): 붙든 값과 그 기울기 리프트의 차이가 양 끝 전위의 4 eps 안이면 0으로
두면 1/omega^2 부풀림이 없어지고(1·2·4 ulp: 0.01~100 Hz에서 최대 7e-15) 진짜 순환은 비트 그대로 남습니다. 넣지는 않았습니다:
100 GHz 다중극 문서의 장을 최대 1.0e-11(E)과 2.9e-10(H) 바꿔 1 MHz 이상에 등록한 1e-12를 넘고, 붙든 값을 1 ulp 바꿀 때의
흔들림이 가장 거친 두 메시에서 커집니다(E 1.4e-10에서 2.7e-10, 3.5e-11에서 4.9e-11).

상태 공간 첫 줄처럼 한계가 kappa eps보다 낮으면 어떤 컴퓨터도 맞출 수 없습니다. 그런 한계와 첫 줄의 계수 4는 아직 정해지지 않았습니다.

## 메시 생성기의 반올림

macOS에서 Qhull의 판정은 곱셈-덧셈을 합쳐 일부 공원(共圓) 사각형의 다른 대각선을 택합니다([meshine](../../../../packages/meshine/overview.md)).
두 플랫폼 모두 플랫폼의 sin과 cos로 만든 입력이 마지막 비트에서 다릅니다. 메시가 다르고, 그에 달린 결과도 시험의 정밀도에서 다릅니다.

| 시험 | 플랫폼 | 등록 기준 | 그곳에서 잰 값 | Linux | 판정 |
|---|---|---|---|---|---|
| `tests/simcase/test_mechanics_regions.py::test_r4_lame_thick_cylinder_converges_at_second_order` | macOS, Windows | orders >= 1.8 | 1.73 (macOS), 1.75 (Windows) | 1.89 | 등록, 미충족 (macOS, Windows) |
| `tests/simcase/test_mechanics_connections3d.py::test_the_axial_frequency_of_a_rod_with_a_tip_mass_and_a_spring` | macOS | orders >= 1.8 | 1.75 | >= 1.8 | 등록, 미충족 (macOS) |
| `tests/simcase/test_flow2d_prescribed_flow.py::test_q3_a_developing_channel_changes_by_less_than_a_percent` | macOS | change < 1 % | 1.43 % | 0.88 % | 등록, 미충족 (macOS) |
| `tests/simcase/test_mhd2d_user_findings.py::test_the_pressure_drop_between_two_applied_pressures` | macOS | second error below half the first | 0.0240 against 0.0223 | below | 등록, 미충족 (macOS) |
| `tests/simcase/test_mhd2d_user_findings.py::test_an_inlet_beside_a_wall_says_that_its_mean_pressure_does_not_converge` | macOS | 4.9e-4 within 20 % | 7.8e-4 | within | 등록, 미충족 (macOS) |
| `tools/tests/test_warning_guide.py::test_the_skin_depth_run` | macOS | 9.42 within 0.02 | 9.528 | within | 등록, 미충족 (macOS) |
| `tools/tests/test_warning_guide.py::test_the_sliding_contact_run` | macOS | 5.49 within 0.01 | 5.473 | within | 등록, 미충족 (macOS) |
| `tools/tests/test_engine_guides.py::test_elastic_arm` | macOS | 22.3 MPa within 1 % | 23.08 MPa | within | 등록, 미충족 (macOS) |
| `tests/sipi/test_conductor.py::test_coupled_resistance_refinement_and_return_currents` | macOS | coarse against fine < 5 % | 5.05 % | 4.09 % | 등록, 미충족 (macOS) |
| `tests/sipi/test_roughness.py::test_coupled_r_and_internal_l_refinement` | macOS | coarse against fine < 5 % | 5.05 % | below | 등록, 미충족 (macOS) |
| `tests/simcase/test_em_electrostatic_actuation2d.py::test_a_soft_block_with_corners_keeps_its_limit_and_warns` | macOS | its warning codes | W-ACTUATION-EARLY-INSTABILITY as well: the loss of stability counted on a state before the voltage maximum | the loss at the voltage maximum, 1439.75 V, whose lowest stiffness eigenvalue is -3.4e-10 (1.4e-2 one state before) | 등록, 미충족 (macOS) |
| `tests/simcase/test_homogenization_mesh_warning.py::test_two_errors_that_cancel_are_told` | macOS | the warning names the effective stiffness | names the shear modulus yz | as registered | 등록, 미충족 (macOS) |
| `tests/galerkin/test_cyclic_symmetry3d.py::test_a16_how_slender_a_ring_may_be` | Windows | the slender ring warns | refused instead | warns | 등록, 미충족 (Windows) |
| `tests/galerkin/test_frame3d_nonlinear_control.py::test_an_arch_bifurcation_is_placed_and_classified_on_coarse_steps` | Windows | bifurcation within 1e-5 | 2.3e-5 | within | 등록, 미충족 (Windows) |
| `tests/meshine/test_refine_cost.py::test_the_old_implementations_give_the_same_mesh` | macOS, Windows | conforming Delaunay (1000-gon in a box) | 1 edge over | 0 | 등록, 미충족 (macOS, Windows) |
| `tests/meshine/test_delaunay_final_mesh.py::test_m3_m4_m5_counts_quality_and_unchanged_meshes` | macOS | the holes mesh unchanged | changed | unchanged | 등록, 미충족 (macOS) |
| `tests/galerkin/test_crosscheck_skfem_fracture2d.py::test_stored_skfem_crack_tip_integrals` | macOS, Windows | the stored mesh's fingerprint | 25174 (macOS), 25075 (Windows) nodes | 25083 | 등록, 미충족 (macOS, Windows) |
| `tests/galerkin/test_crosscheck_circuit_eddy_current3d.py::test_v9_getdp_on_the_same_mesh` | macOS | wire current within 1e-8 of GetDP | 3.2e-7 (another mesh) | 4.7e-13 | 등록, 미충족 (macOS) |
| `tests/simcase/test_richards2d_two_mesh_references.py::test_the_two_mesh_references_reproduce` | macOS | the stored error to 1e-9 | 0.2273 against 0.2298 | equal | 등록, 미충족 (macOS) |
| `tests/simcase/test_electrochemistry_step_halving.py::test_a2_a_long_step_after_a_short_first_step_is_judged_and_warns` | macOS | its currents printed to 4 digits | another 4th digit | as printed | 등록, 미충족 (macOS) |
| `tests/simcase/test_electrochemistry_step_halving.py::test_a5_a_coarse_unique_step_is_named_as_possibly_coarse` | macOS | the same | another 4th digit | as printed | 등록, 미충족 (macOS) |

플랫폼 사이에 메시가 같아지면 다시 잽니다. 그때까지는 그대로 둡니다.

## 결정 대기

제품의 결정이나 다른 작업이 남았습니다: 풀이가 멈춘 곳에서 어느 답이 맞는지, 폭주가 어느 거절 코드를 내는지, CAD 작업 자신의 시험.

| 시험 | 플랫폼 | 등록 기준 | 그곳에서 잰 값 | Linux | 판정 |
|---|---|---|---|---|---|
| `tests/simcase/test_richards2d_recheck_references.py::test_the_recheck_references_reproduce` | macOS | C10's stored e | 0.00979 against 0.1199 | equal | 등록, 미충족 (macOS) |
| `tests/simcase/test_richards2d_review_atmospheric.py::test_ak21_the_stall_beside_clay_loam_names_air_entry_head` | macOS | refused at the stall | not refused | refused | 등록, 미충족 (macOS) |
| `tests/simcase/test_richards2d_step_check.py::test_the_warning_comes_first_whatever_the_share` | macOS | each large change's shares above the limit | not all: the bottom inflow's estimate passes 0.03 with a share of 7e-9 | all: the bottom inflow's estimate is 0.026 (share 7e-9), at the onset of drainage, which the coarse run's own halving decides | 등록, 미충족 (macOS) |
| `tests/simcase/test_electrochemistry_start_review.py::test_a_restart_that_reaches_a_clearly_negative_concentration_is_refused` | macOS | the 10 s step from 0 V is refused | warned (the first attempt converged) | refused | 등록, 미충족 (macOS) |
| `tests/simcase/test_thermoelectric3d_documents.py::test_k4_an_interval_of_thermal_runaway_is_named` | macOS | E-OUTSIDE-VALID | E-LOOP-DIVERGED: from Newton step 45 on, the longer trial steps leave the table and steps of 3e-5 to 6e-5 of the Newton step are taken, up to the limit of 50 | E-OUTSIDE-VALID: at step 20 every halving, the shortest included, leaves the table | 등록, 미충족 (macOS) |
| `tests/simcase/test_studio_finite_plasticity3d.py::test_w1_the_p1_warning_at_the_element_order` | macOS | two warnings | one (rounding decides a halving) | two | 등록, 미충족 (macOS) |
| `tests/galerkin/test_compressible_flow_boundaries.py::test_a_shock_held_at_the_exit_is_warned_and_a_stop_at_the_inlet_says_why` | Windows | the run stops and names the inlet | runs to its end | stops at 0.858 s | 등록, 미충족 (Windows) |
| `tests/simcase/test_studio_cad_memory.py::test_the_watchdog_refuses_a_child_that_allocates_past_its_limit` | macOS | peak_mb within the watchdog's threshold + 55 MB | 378.9 to 429 MB against 376 | within | 등록, 미충족 (macOS) |
| `tests/simcase/test_cad_modes_corpus.py::test_corpus_is_what_its_builder_writes` | Windows | the corpus as stored | a backslash record path | equal | 등록, 미충족 (Windows) |
| `tools/tests/test_examples_smoke.py::test_example_runs[simcase/busbar_losses.py]` | macOS | busbar_losses.py within 900 s | above 900 s | 232 s | 등록, 미충족 (macOS) |

각 항목은 결정이 날 때까지 둡니다.
