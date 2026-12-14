# Changed

## English

- Tests: **the region mechanics examples check their force balance against a gate scaled by the load.** The imbalance of `thermoelastic_regions` is the residual of the linear solve: the support reaction is about 1e-7 N/m, but the thermal-equivalent loads sum to |f| = 1.7e7 N/m. Its round-off floor (about 2.5e-6 N/m) lies above the previous absolute gate of 1e-6 N/m. Three meshes of the same density gave 7.6e-7 to 9.9e-7 N/m, and a CI runner gave 1.12e-6. The gate is now max(1e-6 max(1, |reaction|), 1e-12 Σ|load|) per component, 1.7e-5 N/m for that example; `elastic_regions` keeps 3.0e-2. Changed after the result; no solver output changes.

## 한국어

- 시험: **영역 역학 예제가 힘 균형을 하중에 비례한 게이트로 확인합니다.** `thermoelastic_regions`의 불균형은 선형 풀이의 잔차입니다. 지지 반력은 약 1e-7 N/m이지만 열 등가 하중의 합 |f|는 1.7e7 N/m입니다. 그래서 반올림 바닥(약 2.5e-6 N/m)이 이전의 절대 게이트 1e-6 N/m보다 높습니다. 같은 밀도의 메시 세 개에서 7.6e-7–9.9e-7 N/m, CI 러너 하나에서 1.12e-6이 나왔습니다. 이제 성분마다 max(1e-6 max(1, |반력|), 1e-12 Σ|하중|)로 확인하며, 이 예제에서는 1.7e-5 N/m입니다. `elastic_regions`는 3.0e-2 그대로입니다. 결과를 본 뒤 바꾼 기준이며, 풀이 출력은 바뀌지 않습니다.
