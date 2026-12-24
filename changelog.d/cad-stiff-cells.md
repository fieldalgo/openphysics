# Added

## English

- `simcase`: **a CAD structural record says when its first-order elements are clearly too stiff.** A coarse mesh of linear tetrahedra bends too little, and nothing said so: a thin cantilever two elements through its thickness moves 0.64 times as far as it should. The record of a `structural` or `thermo_structural` study at order 1 now has the optional key `stiff_cells`: the stiffest part and an estimate, from the solution's own stress, of its deflection over the true one (of its elastic energy under a temperature or a prescribed displacement). It is an estimate, within 0.03 above 0.8 and up to 0.16 away below on the models measured; a part 5 to 15 % too stiff may have none, so **a record without the key is not thereby accurate**. No value changes, and a record without it stays as it was to the byte. `simcase.too_stiff_bodies` gives the estimate below its limits for any linear mesh. Studio reads the key and does not show it yet. [CAD document version 16, section 20](docs/packages/simcase/cad_document_v16.md#20-a-first-order-structure-that-is-too-stiff).

## 한국어

- `simcase`: **CAD 구조 기록이 1차 요소가 뚜렷이 뻣뻣할 때 이를 말합니다.** 성긴 선형 사면체 메시는 실제보다 덜 휘는데, 이를 알리는 것이 없었습니다. 두께에 요소가 둘인 얇은 외팔보는 움직여야 할 만큼의 0.64배만 움직입니다. 이제 1차로 푼 `structural`과 `thermo_structural` 연구의 기록에 선택 키 `stiff_cells`가 있습니다. 가장 뻣뻣한 덩어리와, 해 자체의 응력에서 어림한 실행의 처짐 / 참 처짐(온도나 지정 변위가 있으면 탄성 에너지)을 담습니다. 이것은 추정이며, 잰 모델에서 비가 0.8을 넘으면 0.03 안에서 맞았고 그 아래에서는 0.16까지 달랐습니다. 5~15 % 뻣뻣한 부품에는 없을 수 있으므로 **이 키가 없다고 기록이 정확한 것은 아닙니다**. 값은 바뀌지 않고, 키가 없는 기록은 바이트까지 전과 같습니다. `simcase.too_stiff_bodies`가 어느 선형 메시에서나 한계보다 작은 추정을 줍니다. Studio는 이 키를 읽지만 아직 보여 주지 않습니다. [CAD 문서 버전 16의 20절](packages/simcase/cad_document_v16.md#20-너무-뻣뻣한-1차-구조).
