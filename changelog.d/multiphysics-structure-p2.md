# Added

## English

- The structure of a coupled 3D chain can be solved on ten-node tetrahedra: `"element_order": 2` on a `mechanics.thermoelastic3d` entry of a multiphysics document, which was refused until now. It takes the temperature of `thermal.steady3d` or `thermal.conjugate3d`, with its values at the edge midpoints where the heat is quadratic, and the force of a fluid at the corners and midpoints of the faces. A wall that bends needs it: a clamped strip with one such element through its thickness deflects within 1.2 % of beam theory, where a linear one gives 35 %. The default stays linear, and documents without the key are unchanged. Studio's multiphysics page does not run such a document. See [the structure on ten-node tetrahedra](docs/packages/simcase/multiphysics_document.md#the-structure-on-ten-node-tetrahedra).

## 한국어

- 3D 사슬의 구조를 10절점 사면체로 풀 수 있습니다: 다중물리 문서의 `mechanics.thermoelastic3d` 항목에 `"element_order": 2`를 줍니다. 지금까지는 거부했습니다. `thermal.steady3d`나 `thermal.conjugate3d`의 온도를 받으며, 열이 2차식이면 모서리 중점의 값도 받습니다. 유체의 힘은 면의 꼭짓점과 중점에서 받습니다. 휘는 벽에 필요합니다. 두께에 이런 요소가 하나인 양 끝 고정 띠의 처짐은 보 이론과 1.2 % 안에서 맞고, 선형 요소는 35 %만 냅니다. 기본은 그대로 선형이며 이 키가 없는 문서는 바뀌지 않습니다. Studio의 다중물리 쪽은 이런 문서를 실행하지 않습니다. [10절점 사면체로 푸는 구조](packages/simcase/multiphysics_document.md#10절점-사면체로-푸는-구조)를 보십시오.
