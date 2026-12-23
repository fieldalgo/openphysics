# Added

## English

- Studio CAD worker: **`--face-geometry` gives each face-table row of a plane, cylinder, cone or sphere its geometry, in part and assembly replies.** A plane gives its point and outward unit normal, a cylinder its axis point, axis and radius, a cone its apex, axis and half angle in degrees, and a sphere its centre and radius. An assembly row keeps version 13's `geometry` and `placed_geometry`, and gains the radius, the half angle and the sphere in both. Part and assembly rows give the same numbers for a face. Without the option no reply changes by a byte. A plane's outward normal is the kernel's own: on all 2,855 planes of the corpus' import documents it equals the normal version 13 finds by testing a point inside each face, so the option adds no kernel query per face. [CAD document version 16](docs/packages/simcase/cad_document_v16.md).

## 한국어

- Studio CAD 작업기: **`--face-geometry`가 부품과 어셈블리 응답에서 평면·원기둥·원뿔·구 면 행마다 기하를 줍니다.** 평면은 점과 바깥 단위 법선을, 원기둥은 축 위의 점·축·반지름을, 원뿔은 꼭짓점·축·반각(도)을, 구는 중심과 반지름을 줍니다. 어셈블리 행은 버전 13의 `geometry`와 `placed_geometry`를 그대로 두고, 둘 다에 반지름·반각·구를 더합니다. 같은 면이면 부품 행과 어셈블리 행의 숫자가 같습니다. 옵션이 없으면 어떤 응답도 한 바이트도 바뀌지 않습니다. 평면의 바깥 법선은 커널이 주는 법선입니다. 말뭉치 가져오기 문서의 평면 2,855개 모두에서 그 법선이 버전 13이 면 안의 점을 시험해 찾는 법선과 같아서, 옵션이 면마다 커널 질의를 더하지 않습니다. [CAD 문서 버전 16](packages/simcase/cad_document_v16.md).
