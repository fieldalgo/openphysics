# Fixed

## English

- `simcase` Studio: **the stress colours of a CAD structural result no longer mix two bonded bodies** (CAD document version 11 section 10). The surface's von Mises and principal stresses at a vertex were the mean over every tetrahedron around it, whatever its body. On the rim of a bonded contact that is the stress of neither material, and a finer mesh did not help: two bonded tubes (200 and 70 GPa, inner pressure 100 MPa) have 261.6 and 96.3 MPa at the joint and showed about 180. Now the mean is over the vertex's own body, and a node on the exposed faces of several bodies is one surface vertex of each. Position, displacement and temperature are the same at both. The range of the colours can change with them. This holds at element order 1 and 2, and for every saved time of a coupled thermo-elastic study. The stress of each tetrahedron, the largest values per body and records of one body are unchanged. The version 16 contract names this as the one exception to its promise that a run using no new feature gives version 15's record bit for bit. A saved record keeps the colours it was written with: run the study again.

## 한국어

- `simcase` Studio: **CAD 구조 결과의 응력 색이 접합된 두 물체를 더는 섞지 않습니다**(CAD 문서 버전 11 10절). 표면 정점의 폰 미제스 응력과 주응력은 물체를 가리지 않고 둘레의 모든 사면체를 평균한 값이었습니다. 접합면 테두리에서는 어느 재료의 응력도 아니었고 메시를 줄여도 나아지지 않았습니다. 접합된 두 관(200과 70 GPa, 안쪽 압력 100 MPa)은 접합면에서 261.6과 96.3 MPa인데 약 180으로 보였습니다. 이제 그 정점의 물체에 속한 사면체만 평균하고, 여러 물체의 드러난 면이 함께 쓰는 절점은 물체마다 표면 정점 하나씩이 됩니다. 위치, 변위, 온도는 두 정점이 같습니다. 색의 범위도 함께 바뀔 수 있습니다. 요소 차수 1과 2, 연성 열탄성 스터디의 모든 저장 시각에 적용됩니다. 사면체마다의 응력, 물체별 최대값, 물체가 하나인 기록은 그대로입니다. 버전 16 계약은 이것을, 새 기능을 쓰지 않는 실행이 버전 15의 기록을 비트까지 같게 준다는 약속의 유일한 예외로 적습니다. 저장된 기록은 쓰일 때의 색을 유지하므로 스터디를 다시 실행해야 합니다.
