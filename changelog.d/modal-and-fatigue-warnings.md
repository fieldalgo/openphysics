# Fixed

## English

- `simcase`: **answers that were far too small, without a word, now come with a warning; the numbers are unchanged.**
  - `mechanics.random_vibration3d`: a bar shaken along its axis without its axial mode showed almost no displacement and no stress. `W-MODES-INCOMPLETE` now also looks at the modes left out above the band.
  - `mechanics.response_spectrum3d`: `zero_period_acceleration` silenced `W-MODES-INCOMPLETE` even where the missing modes lie on the amplified part of the spectrum (up to 90 % too small).
  - `mechanics.response_spectrum3d` with `"srss"`: the two bending modes of a square section are combined as unrelated (up to 28 % too small). New `W-CLOSE-MODES`.
  - `results.fatigue`: `maximum_principal` counts a reversed stress with half its range (323 times the life in one case), and `signed_von_mises` does so for a reversed shear; a constant stress across the one that swings hides a part of the range from both. New `W-FATIGUE-SIGN`, with both damage sums.
- `galerkin`: `RandomVibration3DResult.missing_mode_change`, `response_spectrum3d.combination_checks` and `fatigue.reference_stress`, which these warnings use.

## 한국어

- `simcase`: **아무 말 없이 훨씬 작게 나오던 답에 이제 경고가 붙습니다. 숫자는 그대로입니다.**
  - `mechanics.random_vibration3d`: 막대를 축 방향으로 흔드는데 축 방향 모드가 빠지면 변위와 응력이 거의 0으로 나왔습니다. 이제 `W-MODES-INCOMPLETE`가 대역 위에 있는 빠진 모드도 봅니다.
  - `mechanics.response_spectrum3d`: 빠진 모드가 스펙트럼의 증폭 구간에 있어도 `zero_period_acceleration`을 주면 `W-MODES-INCOMPLETE`가 꺼졌습니다(90 %까지 작음).
  - `mechanics.response_spectrum3d`의 `"srss"`: 정사각 단면의 두 굽힘 모드를 서로 무관하다고 보고 더합니다(28 %까지 작음). 새 `W-CLOSE-MODES`.
  - `results.fatigue`: `maximum_principal`은 부호가 바뀌는 응력의 범위를 절반으로 셉니다(한 경우 수명 323배). `signed_von_mises`는 부호가 바뀌는 전단에서 그렇습니다. 흔들리는 응력의 옆 방향에 멈춰 있는 응력도 두 값 모두에서 범위의 일부를 가립니다. 새 `W-FATIGUE-SIGN`이 두 손상 합을 적습니다.
- `galerkin`: 이 경고들이 쓰는 `RandomVibration3DResult.missing_mode_change`, `response_spectrum3d.combination_checks`, `fatigue.reference_stress`.
