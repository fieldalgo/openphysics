# Added

## English

- CAD worker: **the STEP listing gives the file's product tree, `tree`** (cad_document_v16.md section 4.2.1, draft):
  `null` for a file without an assembly, else each product that holds solids once (`name`, its solids' `items`) and
  every occurrence of one (`occurrence` as `solids` gives it, `product`, `root`, `name`, `placement`, `determinant`,
  `scale`). `placement` is the transform the file composes from the root to the occurrence, in version 13's form: a
  translation in mm and a rotation as a unit axis and an angle in degrees in (0, 180], a quarter or half turn about x,
  y or z written exactly, the identity omitted. Studio's list route passes it on. Nothing reads it yet: the assembly
  document built from it comes later.

## 한국어

- CAD 작업기: **STEP 목록이 파일의 제품 트리 `tree`를 줍니다**(cad_document_v16.md 4.2.1절, 초안). 조립체가 없는
  파일에서는 `null`이고, 그렇지 않으면 솔리드를 가진 제품마다 한 번(`name`, 그 솔리드의 `items`), 그리고 그 제품의
  배치마다 하나(`solids`가 주는 `occurrence`, `product`, `root`, `name`, `placement`, `determinant`, `scale`)를
  적습니다. `placement`는 파일이 루트에서 그 배치까지 합성한 변환을 버전 13의 꼴로 적은 것입니다: mm 단위의 이동,
  단위 축과 (0, 180]도의 각으로 적은 회전, x·y·z축에 대한 4분의 1 또는 반 바퀴는 정확히, 항등은 생략. Studio의
  목록 경로가 이를 그대로 넘깁니다. 아직 읽는 곳은 없습니다: 이것으로 만드는 조립체 문서는 나중입니다.
