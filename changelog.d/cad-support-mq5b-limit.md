# Changed

## English

- Docs: **the CAD support page records MQ5b's flat boundary slivers as a known limit.** At h 2 mm and curve tolerance 0.01 mm MQ5b's smallest V / h_loc³ is 7.47e-7, below K2's floor of 1e-6 (5.98e-6 at h 1 mm, the same mesh). The worst tetrahedra are lens slivers between two locked facets of one curved face, folded by about 4.3°, which refinement cannot split. A point inward from the folded edge removes them only when the radius-edge bound is lifted for cap removal, and it lowers the smallest volume ratio on other settings, so it was not adopted. MQ5b stays registered. [CAD support](docs/packages/simcase/cad_support.md).

## 한국어

- 문서: **CAD 지원 페이지가 MQ5b의 납작한 경계 sliver를 알려진 한계로 적습니다.** h 2 mm, 곡선 허용 오차 0.01 mm에서 MQ5b의 가장 작은 V / h_loc³는 7.47e-7로 K2 바닥 1e-6 아래입니다(같은 메시인 h 1 mm에서는 5.98e-6). 가장 나쁜 사면체는 한 곡면의 잠긴 facet 두 장 사이에서 약 4.3° 꺾인 렌즈 sliver이고, 다듬기는 이를 나눌 수 없습니다. 꺾인 변 안쪽에 둔 점은 cap 제거에서 반지름-변 비 경계를 풀어야만 이를 없애고 다른 설정의 가장 작은 부피 비를 낮추므로 채택하지 않았습니다. MQ5b는 registered로 남습니다. [CAD 지원](packages/simcase/cad_support.md).
