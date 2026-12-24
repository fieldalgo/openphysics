# Changed

## English

- `simcase`: **The parameter-fitting page says what an error shared by a curve's points, a missing offset, weights and swapped exponentials do.** A calibration shift per curve of 0.5, 1 and 2 σ leaves the shared parameter's 95 % interval covering in 73, 49 and 25 % of draws, 42, 52 and 38 of 200 misses with no warning; the remedy, an offset parameter per curve, is shown for callable curves (b covered in 190 of 200 draws against 120 without, a new test), and stated as not declarable for document curves yet. A decay without the offset its data carry gives 112 of 150 clean reports at 1 σ with the amplitude covered in 6 %, and 14 of 150 at 2 σ. Weight 100 on the longer curve raises "a local minimum or a wrong model" to 32 of 300 correct fits from 5 of 300, so a model is tested with σ only first. Two exponentials started the other way round converge with the pairs swapped. [Parameter fitting](docs/packages/simcase/fit.md#several-curves).

## 한국어

- `simcase`: **매개변수 맞춤 페이지가 곡선의 점들이 함께 갖는 오차, 빠진 오프셋, 무게, 바뀐 지수 함수가 하는 일을 말합니다.** 곡선마다 0.5, 1, 2 σ의 교정 이동이 있으면 공유 매개변수의 95 % 구간은 회차의 73, 49, 25 %에서 포함하고, 놓친 200회 중 42, 52, 38회는 경고가 없습니다. 처방인 곡선마다의 오프셋 매개변수를 호출 가능 객체 곡선에 보이고(b가 200회 중 190회 포함, 없으면 120회, 새 시험), 문서 곡선에는 아직 밝힐 수 없다고 말합니다. 데이터가 가진 오프셋 없이 맞춘 감쇠는 1 σ에서 보고 150개 중 112개가 깨끗하고 진폭은 6 %에서 포함하며, 2 σ에서 150개 중 14개가 깨끗합니다. 긴 곡선에 무게 100을 주면 올바른 맞춤 300회 중 "a local minimum or a wrong model"이 5회에서 32회로 늘므로, 모델은 먼저 σ만으로 시험합니다. 반대 순서로 시작한 두 지수 함수는 짝이 바뀐 채 수렴합니다. [매개변수 맞춤](packages/simcase/fit.md#여러-곡선).
