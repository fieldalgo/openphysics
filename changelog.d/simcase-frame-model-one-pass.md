# Changed

## English

- `simcase`: a frame model groups its galerkin members per document member in one pass (it scanned them once per member: 51 s to build a model of 8,330 members in 199,920 parts, now under 3 s), and a frame result computes its summary once.

## 한국어

- `simcase`: 골조 모델이 galerkin 부재를 문서 부재별로 한 번에 묶습니다(전에는 부재마다 전부 훑어, 8,330개 부재를 199,920조각으로 나눈 모델에 51 s가 걸렸고 이제 3 s 안). 골조 결과는 요약을 한 번만 계산합니다.
