# Fixed

## English

- `simcase`, `galerkin`: **a response spectrum whose modes lie where the spectrum has come down to the zero-period acceleration now says so.** Such modes peak together, but SRSS and CQC take them as unrelated: the shipped example's base shear was 76.9 N against 116.7 N for the static answer. New `W-RIGID-MODES`, and `rigid_range_change` in `combination_checks`. The numbers are unchanged. That example now has a spectrum that comes down at 0.01 s instead of 0.03 s, so that its first mode is amplified, and raises no warning.

## 한국어

- `simcase`, `galerkin`: **응답 스펙트럼의 모드가, 스펙트럼이 영주기 가속도까지 내려온 구간에 있으면 이제 알립니다.** 그런 모드는 함께 최댓값에 이르는데 SRSS와 CQC는 서로 무관하다고 봅니다. 함께 배포하는 예제의 밑면 전단은 76.9 N이었고 정적 답은 116.7 N입니다. 새 `W-RIGID-MODES`와 `combination_checks`의 `rigid_range_change`. 숫자는 그대로입니다. 그 예제의 스펙트럼은 0.03초 대신 0.01초에서 내려오게 바꾸었습니다. 이제 첫 모드가 증폭 구간에 있고 경고가 없습니다.
