# Changed

## English

- `simcase` Studio: **second-order structural results read the stress at the nodes.** The stress of a body's elements is averaged at each node they share, and the maps, their ranges and new keys beside the element means (`max_von_mises_nodal_pa`, its place, and the largest and smallest principal stress) use it, with straight edges as with curved ones. On 42 runs whose answer is known it was 11.5 % low to 7.3 % high, where the element means were 1.4 to 51 % low and the colours 2 to 69 % low. **The same model at second order therefore shows a larger stress than before.** Bodies are never averaged together. The element means keep their keys and meaning, first-order records are unchanged, and older records open as before. VTU and XDMF exports gain `von_mises_stress_nodal`, and a node that bonded bodies share is then one point of each. [Section 15.5](docs/packages/simcase/cad_document_v16.md#155-results).
- `simcase` Studio: a structural record says when a body's largest stress stands at the edge of a face held in every direction (`held_edge_maxima`), where the stress may have no final value as the mesh gets finer. No value changes. [Section 26](docs/packages/simcase/cad_document_v16.md#26-a-largest-stress-at-the-edge-of-a-held-face).
- `simcase`: the VTU and XDMF exports of a study with curved edges put each edge's node where the record has it, not at the edge's straight midpoint.
- `simcase` Studio: the note of a largest stress in a nearly flat element says where that element is: the faces near it, and its longest and shortest edge (`faces`, `touched`, `longest_edge_mm`, `shortest_edge_mm` in `flat_maxima`). [Section 22.1](docs/packages/simcase/cad_document_v16.md#221-the-key).

## 한국어

- `simcase` Studio: **2차 구조 결과의 응력을 절점에서 읽습니다.** 한 바디의 요소들이 함께 쓰는 절점마다 그 응력을 평균하며, 색과 그 범위, 요소 평균 곁의 새 키(`max_von_mises_nodal_pa`와 그 자리, 가장 큰 주응력과 가장 작은 주응력)가 이것을 씁니다. 곧은 변과 휘어진 변 모두입니다. 답을 아는 실행 42개에서 11.5 % 작은 것부터 7.3 % 큰 것까지였고, 요소 평균은 1.4~51 %, 색은 2~69 % 작았습니다. **그래서 같은 모델을 2차로 풀면 응력이 전보다 크게 나옵니다.** 바디끼리는 평균하지 않습니다. 요소 평균의 키와 뜻은 그대로이고, 1차 기록은 바뀌지 않으며, 전의 기록도 그대로 열립니다. VTU와 XDMF 내보내기에 `von_mises_stress_nodal`이 생기고, 그때 붙은 바디들이 함께 쓰는 절점은 바디마다 한 점이 됩니다. [15.5절](packages/simcase/cad_document_v16.md#155-결과).
- `simcase` Studio: 구조 기록이 바디의 최대 응력이 모든 방향으로 고정한 면의 가장자리에 있음을 말합니다(`held_edge_maxima`). 그곳의 응력은 메시를 줄여도 끝값이 없을 수 있습니다. 값은 바뀌지 않습니다. [26절](packages/simcase/cad_document_v16.md#26-고정한-면의-가장자리에-있는-최대-응력).
- `simcase`: 휘어진 변을 쓰는 연구의 VTU와 XDMF 내보내기가 모서리의 절점을 곧은 중점이 아니라 기록에 있는 자리에 놓습니다.
- `simcase` Studio: 거의 납작한 요소에 있는 최대 응력의 알림이 그 요소의 자리를 말합니다. 가까이에 있는 면들과 요소의 가장 긴 모서리, 가장 짧은 모서리입니다(`flat_maxima`의 `faces`, `touched`, `longest_edge_mm`, `shortest_edge_mm`). [22.1절](packages/simcase/cad_document_v16.md#221-키).
