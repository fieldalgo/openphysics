# Fixed

## English

- `simcase`: **`build_thermal3d_mesh` refuses a component made of one `layers` feature with footprint layers, whatever the footprint's regions are called.** With a region named `plate` it meshed the whole domain rectangle without a word: 320 mm³ for a part of 96 mm³. With any other name it was refused in a sentence that did not say why. The refusal now names the layer and what to write instead, an `extrude` feature for each region ([mesh routes](docs/packages/simcase/thermal_steady3d.md)). Document runs were not affected: they take one component, so they never had a footprint.

## 한국어

- `simcase`: **`build_thermal3d_mesh`는 발자국 층이 있는 `layers` 피처 하나로만 된 구성 요소를 발자국의 영역 이름과 상관없이 거부합니다.** 영역 이름이 `plate`이면 알림 없이 도메인의 사각형 전체를 메시로 만들어, 96 mm³인 부품이 320 mm³가 됐습니다. 다른 이름이면 까닭을 말하지 않는 문장으로 거부했습니다. 이제 거부 문장이 해당 층과, 대신 적을 것(영역마다 `extrude` 피처)을 알려 줍니다([메시 경로](packages/simcase/thermal_steady3d.md)). 문서 실행은 구성 요소를 하나만 받아 발자국이 없으므로 영향이 없었습니다.
