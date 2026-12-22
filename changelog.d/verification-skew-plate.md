# Added

## English

- `galerkin`: **verification case: a skew plate under pressure.** Compared with the NAFEMS LE6 target quoted by the Abaqus Benchmarks Guide (0.802 MPa); computed 0.8196 MPa at n = 128. Both criteria are registered, not met (2.19 % against 2 %; the change does not fall). A later study found that this plate, 10 mm thick and held in deflection only, settles 2.4 % above the target, which agrees with thin-plate theory. [Verification collection](docs/packages/galerkin/verification_collection.md).

## 한국어

- `galerkin`: **검증 문제: 압력을 받는 기울어진 판.** Abaqus Benchmarks Guide가 인용한 NAFEMS LE6 목표값 0.802 MPa와 비교하며, n = 128의 계산값은 0.8196 MPa입니다. 두 기준 모두 등록, 미충족입니다(기준 2 %에 2.19 %, 변화가 줄지 않음). 나중에 확인한 결과, 두께 10 mm에 처짐만 구속한 이 판의 값은 얇은 판 이론과 맞는 목표값보다 2.4 % 큰 곳으로 모입니다. [검증 문제 모음](packages/galerkin/verification_collection.md).
