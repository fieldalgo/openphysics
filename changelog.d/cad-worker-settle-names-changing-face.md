# Fixed

## English

- CAD worker: **when sampling a model for meshing does not settle within its eight rounds, the CAD_MESH_UNSUPPORTED surface refusal names a face that the last round was still changing.** It used to name the body's first face that still had triangles, which could be a face that was not involved. NIST CTC-05 at h 2 mm (X3b) was refused naming a 43 mm² sphere (face 4331), while the rounds were still changing two large cylinders (faces 3327 and 4526); it is now refused naming face 4526. The refusal itself and when it is given are unchanged.

## 한국어

- CAD 작업기: **메시용 표본이 8라운드 안에 자리잡지 않을 때, CAD_MESH_UNSUPPORTED surface 거부가 마지막 라운드에 아직 바뀐 면을 지목합니다.** 전에는 삼각형이 남은 몸체의 첫 면을 지목해, 관련 없는 면이 지목될 수 있었습니다. NIST CTC-05의 h 2 mm(X3b)는 43 mm² 구(면 4331)를 지목하며 거부되었지만, 라운드가 실제로 바꾸던 것은 큰 원기둥 둘(면 3327과 4526)이었습니다. 이제는 면 4526을 지목하며 거부됩니다. 거부 자체와 거부되는 조건은 그대로입니다.
