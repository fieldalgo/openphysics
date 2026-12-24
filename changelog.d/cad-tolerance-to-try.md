# Added

## English

- `simcase`: **the count before meshing looks for a curve tolerance that fits.** Where holes and fillets set the count of a part, a larger mesh size changes little or even raises it, and Studio could only suggest twice the present tolerance, uncounted. `POST /api/model3d/cad/count` now counts up to three larger tolerances and gives one with its count (`suggested_curve_tolerance_mm`, `suggested_tolerance_estimate`, and the same for a structure's limit). It never gives one at which a face would be sampled too flat to mesh, and none after 20 s. Studio does not show it yet. [CAD document version 16, section 21.4](docs/packages/simcase/cad_document_v16.md#214-a-size-to-try-the-meshers-cap-and-the-memory-refusal).

## 한국어

- `simcase`: **메시 전의 셈이 한도에 맞는 곡선 허용오차를 찾습니다.** 구멍과 필렛이 셈을 정하는 부품은 메시 크기를 키워도 셈이 거의 줄지 않거나 오히려 느는데, Studio는 지금 허용오차의 두 배를 세지 않은 채 권할 수만 있었습니다. 이제 `POST /api/model3d/cad/count`가 더 큰 허용오차를 많아야 셋 세어, 하나를 그 셈과 함께 줍니다(`suggested_curve_tolerance_mm`, `suggested_tolerance_estimate`, 구조의 한도에도 같은 것). 면이 메시하기에 너무 납작하게 샘플링되는 값은 주지 않고, 20초가 지나면 찾지 않습니다. Studio는 아직 보이지 않습니다. [CAD 문서 버전 16의 21.4절](packages/simcase/cad_document_v16.md#214-해-볼-크기-메시-생성기의-상한-메모리-거부).
