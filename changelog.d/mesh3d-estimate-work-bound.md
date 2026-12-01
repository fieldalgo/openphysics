# Changed

## English

- `simcase`: the 3D estimate of a document with a distance grading does bounded work. At most 2.5 × `mesh.element_count_limit` quadrature cells are integrated, and the count stops as soon as a lower bound of the estimate is over the limit. Such a refusal reads "at least N tetrahedra … (…; the count stopped once it was certainly over the limit)" instead of "about N" (`E-MESH-ESTIMATE`; N is the bound at the stop, just above the limit), and carries `tetrahedra` and `lower_bound`. Card 1 with its oxide graded 1 / 40 / 150 µm: 26 s and 1.3 GiB before, 1.2 s and 0.4 GiB now. A document under its limit keeps its estimate bit for bit. The bound is the engine's, scaled by the document's own limit: a caller that raises `element_count_limit` raises the work with it. Studio's size advice, which estimates with the limit lifted, is therefore not given for a document with a distance grading; its answer says so (`advice`) and keeps the engine's refusal. [The estimate under a grading](docs/packages/simcase/geometry_engine3d.md#distance-grading).

## 한국어

- `simcase`: 거리 등급이 있는 문서의 3D 추정이 제한된 양만 일합니다. 구적 셀은 많아야 2.5 × `mesh.element_count_limit`개를 적분하고, 추정의 하한이 한도를 넘는 즉시 세기를 멈춥니다. 그런 거부는 "about N" 대신 "at least N tetrahedra … (…; the count stopped once it was certainly over the limit)"로 읽히며(`E-MESH-ESTIMATE`. N은 멈춘 순간의 하한으로 한도 바로 위), `tetrahedra`와 `lower_bound`를 싣습니다. 산화막에 1 / 40 / 150 µm 등급을 준 카드 1은 이전 26 s와 1.3 GiB, 지금 1.2 s와 0.4 GiB입니다. 한도 아래의 문서는 추정이 비트 단위로 그대로입니다. 이 제한은 엔진의 것이며 문서 자신의 한도에 비례합니다. `element_count_limit`을 올리는 호출자는 일의 양도 함께 올립니다. 그래서 한도를 올려 추정하는 Studio의 크기 조언은 거리 등급이 있는 문서에는 주지 않으며, 그 답이 이를 알리고(`advice`) 엔진의 거부 문구를 그대로 둡니다. [등급이 있을 때의 추정](packages/simcase/geometry_engine3d.md#거리-등급).
