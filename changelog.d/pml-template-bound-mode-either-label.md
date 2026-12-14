# Changed

## English

- Tests: **the template's bound 1.4923 mode is checked against the gain bound, not for a sign.** The mode lies above the silica cladding, so its exact Im n_eff is 0. The computed value is mesh noise inside the bound b (about 2.5e-4): −2.67e-7 and −5.60e-7 on two meshes of the same density (`negative_within_pml_bound`), +1.09e-7 on a third (`resolved_sign`, reported as loss). `test_the_template_bound_mode_is_returned_when_asked_for` now requires the mode with |Im n_eff| ≤ b under either label. Before, it required `negative_within_pml_bound` and Im < 0. C1 still checks the `negative_within_pml_bound` path. Changed after the result. [PML modes](docs/packages/simcase/pml_modes.md).

## 한국어

- 시험: **템플릿의 속박 1.4923 모드는 부호가 아니라 이득 경계로 확인합니다.** 이 모드는 실리카 클래딩보다 위에 있어 참값 Im n_eff가 0입니다. 계산값은 경계 b(약 2.5e-4) 안의 메시 잡음입니다. 같은 밀도의 메시 두 개에서 −2.67e-7, −5.60e-7(`negative_within_pml_bound`)이, 세 번째에서 +1.09e-7(`resolved_sign`, 손실로 보고)이 나옵니다. `test_the_template_bound_mode_is_returned_when_asked_for`는 이제 어느 표시든 그 모드가 반환되고 |Im n_eff| ≤ b인지 확인합니다. 전에는 `negative_within_pml_bound`와 Im < 0을 요구했습니다. `negative_within_pml_bound` 경로는 C1이 계속 확인합니다. 결과를 본 뒤 바꾼 기준입니다. [PML 모드](packages/simcase/pml_modes.md).
