# Added

## English

- `simcase`: **`em.driven3d` takes a matched layer: a guide can go on for ever or open into space.** `pml.pml_thickness` names sides of the domain and thicknesses. The mesh, the layer's strength and its elements follow by themselves, and metal may go through the layer. In eleven registered cases S11 was within 0.007 of the exact value, where an absorbing face in the same place was 0.006 to 0.53 off. The run also says how much came back from the layer (`layer_return`, in Studio too) and warns above 0.02 with the new `W-LAYER-RETURN`: near a cutoff no such layer absorbs well (0.075 comes back at 1.01 times the cutoff). It solves three times for that. New example `em_driven3d_matched_layer`. [A matched layer](docs/packages/simcase/em_driven3d.md#a-matched-layer-the-guide-goes-on-or-opens-into-space).

## 한국어

- `simcase`: **`em.driven3d`가 정합층을 받아, 도파관이 끝없이 이어지거나 공간으로 열릴 수 있습니다.** `pml.pml_thickness`에 정의역의 면과 두께를 적습니다. 메시, 층의 세기, 층 안의 요소는 저절로 정해지며 금속은 층을 지나갈 수 있습니다. 등록한 열한 사례에서 S11은 정확한 값과 0.007 안에서 맞았고, 같은 자리의 흡수 면은 0.006–0.53만큼 틀렸습니다. 실행은 층에서 얼마나 되돌아왔는지도 알려 주며(`layer_return`, Studio에도 있음), 0.02를 넘으면 새 진단 `W-LAYER-RETURN`으로 경고합니다. 차단 주파수 가까이에서는 이런 층이 잘 흡수하지 못합니다(차단 주파수의 1.01배에서 0.075가 되돌아옴). 이를 위해 세 번 풉니다. 새 예제는 `em_driven3d_matched_layer`입니다. [정합층](packages/simcase/em_driven3d.md#정합층-도파관이-이어지거나-공간으로-열릴-때).
