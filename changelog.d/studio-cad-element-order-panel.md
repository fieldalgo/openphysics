# Added

## English

- Studio: **second-order elements in the Studies panel (contract version 16 section 15, draft).** A structural or thermo-structural study has **Element order** (first or second order). At second order the panel says what it costs on the current mesh (about how many unknowns instead of the first-order count; that the direct solver's time and memory grow much faster, with a measured 283 s and 4.8 GB at about 70,000 unknowns; the iterative solver alone above 76,000) and names the curved faces with conditions, whose elements stay flat-sided. `CAD_ELEMENT_ORDER` refusals are worded by reason (a heat study, a material table, different meshes) with what to change. The structural results say that the stresses listed are element means, and a run at second order says so.

## 한국어

- Studio: **스터디 패널의 2차 요소(계약 버전 16 15절, 초안).** 구조와 열-구조 스터디에 **요소 차수**(1차 또는 2차)가 있습니다. 2차에서 패널은 지금 메시에서 드는 비용(1차 개수 대신 약 몇 개의 미지수인지, 직접 솔버의 시간과 메모리가 훨씬 빨리 늘어난다는 것과 미지수 약 70,000개에서 잰 283 s·4.8 GB, 76,000개를 넘으면 반복 솔버만 씀)을 알리고, 조건이 있는 곡면을 이름으로 밝힙니다. 그 요소의 면은 평평하게 남습니다. `CAD_ELEMENT_ORDER` 거부는 이유(열 스터디, 재료 표, 서로 다른 메시)와 바꿀 것을 함께 알립니다. 구조 결과는 표의 응력이 요소 평균이라고 알리고, 2차로 푼 실행은 그렇다고 알립니다.
