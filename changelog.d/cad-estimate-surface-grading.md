# Changed

## English

- `simcase` (CAD Studio): **the expected tetrahedron count adds a surface grading term, `K × G` (stage 7c section 3.1), in place of the unfitted `c_b × B` placeholder.**
  - G sums `A × (1 / s² − 1 / h_b²) / 2` over each body's boundary triangles of the replayed PLC. A is the triangle's area and s its longest edge, capped at the body's size h_b. K is 20.
  - Where `mesh_size` faces exist, each body adds the larger of its own G term and its own octree excess, not their sum.
  - Curved faces sampled at the 0.1 mm curve tolerance keep 2 to 3 mm boundary triangles at every size, and the mesher grades the volume from them. The count had no term for this.
  - On X3 (NIST CTC-05) the meshed count was 1.88 to 9.78 times the expected count at h 8 to 20 mm. With the term it is 1.14 to 1.37 times.
  - Over the 271 meshes of the CAD tests and the registered corpus:
    - the 15 calibration meshes stay at 0.79 to 1.85 times, so `ESTIMATE_FACTOR` stays 1.85;
    - the parts with small curved features (MQ, MF, T, X3) go from up to 101 times to 0.55 to 1.66 times.
  - No registered case that was accepted is refused by `CAD_MESH_LIMIT`. The largest count the term changes is X3's at h 8, about 260 000, against 600 000.
  - No expectation or tolerance changes.

## 한국어

- `simcase`(CAD Studio): **예상 사면체 수에 표면 등급화 항 `K × G`를 더합니다(7c단계 3.1절).** 맞추지 않은 자리표시 `c_b × B`를 대신합니다.
  - G는 재생한 PLC에서 각 몸체의 경계 삼각형마다 `A × (1 / s² − 1 / h_b²) / 2`를 더한 값입니다. A는 삼각형 넓이, s는 몸체 크기 h_b로 위를 자른 가장 긴 변입니다. K는 20입니다.
  - `mesh_size` 면이 있으면 몸체마다 자기 G 항과 자기 팔진트리 초과분의 합이 아니라 큰 쪽을 더합니다.
  - 곡선 허용치 0.1 mm로 표본을 뜬 곡면은 크기와 관계없이 2–3 mm 경계 삼각형을 유지하고, 메셔는 거기서부터 부피를 등급화합니다. 예상 수에는 이를 나타내는 항이 없었습니다.
  - X3(NIST CTC-05)에서 메시 수는 h 8–20 mm에서 예상 수의 1.88–9.78배였습니다. 이 항을 더하면 1.14–1.37배입니다.
  - CAD 시험과 등록 모음의 메시 271개에서:
    - 보정 메시 15개는 0.79–1.85배 그대로이므로 `ESTIMATE_FACTOR`는 1.85를 유지합니다;
    - 작은 곡면 형상이 있는 부품(MQ, MF, T, X3)은 최대 101배에서 0.55–1.66배로 내려옵니다.
  - 받아들이던 등록 사례 중 `CAD_MESH_LIMIT`로 거부되는 것은 없습니다. 이 항이 바꾸는 가장 큰 수는 h 8의 X3로 약 260 000이며, 한계는 600 000입니다.
  - 기대값과 허용오차는 바뀌지 않습니다.
