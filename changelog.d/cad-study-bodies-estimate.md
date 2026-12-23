# Added

## English

- `simcase` Studio: **the estimate of a study that lists its bodies counts as on several meshes** (version 16 section 18.5). The element limit, `tetrahedra` and `nodes` count the whole model, whose mesh it is. The heat's memory and time count the whole model, and the elastic solve's count the listed bodies' share of the expected tetrahedra (`cad_mesh.body_shares`, integrated in full). After meshing, `CAD_RESULT_LIMIT` counts the listed bodies' tetrahedra and nodes for the elastic part. Order 2's unknowns are the listed bodies'. Estimates of other studies are unchanged.

## 한국어

- `simcase` Studio: **바디를 나열한 연구의 추정은 여러 메시에서처럼 셉니다**(버전 16 18.5절). 요소 한도와 `tetrahedra`, `nodes`는 메시를 가진 모델 전체를 셉니다. 열의 메모리와 시간은 모델 전체를 세고, 탄성 풀이의 것은 예상 사면체 가운데 나열한 바디의 몫을 셉니다(`cad_mesh.body_shares`, 끝까지 적분). 메시 뒤에는 `CAD_RESULT_LIMIT`가 탄성 부분에 나열한 바디의 사면체와 절점을 셉니다. 2차의 미지수도 나열한 바디의 것입니다. 다른 연구의 추정은 그대로입니다.
