# Added

## English

- Tests: **nonlinear magnetostatics is judged against `refsol.magnetostatics_nonlinear`.** `tests/galerkin/test_magnetostatics_nonlinear_refsol.py` compares the energies, coenergies and flux linkages of the pre-registered cases N1–N3 (slab, coax with an iron ring, solenoid with an iron core; light and deep saturation) with the independently derived closed forms. The pre-registered criterion is a finest error of at most 2e-3, last two orders of at least 1.8 and a Richardson value within 2e-4. It also checks that the reference curve matches `FrohlichBH` to 1e-11. [2D magnetostatics](docs/packages/galerkin/magnetostatics.md#nonlinear-validation).

## 한국어

- 시험: **비선형 정자기를 `refsol.magnetostatics_nonlinear`로 판정합니다.** `tests/galerkin/test_magnetostatics_nonlinear_refsol.py`가 사전 등록 사례 N1–N3(슬래브, 철 고리 동축, 철심 솔레노이드; 얕은·깊은 포화)의 에너지, 공에너지, 쇄교 자속을 독립 유도한 닫힌 해와 비교합니다. 사전 등록 기준은 가장 고운 메시 오차 2e-3 이하, 마지막 두 차수 1.8 이상, Richardson 2e-4 이내입니다. 기준 곡선이 `FrohlichBH`와 1e-11 안에서 맞는지도 확인합니다. [2D 정자기](packages/galerkin/magnetostatics.md#비선형-검증).
