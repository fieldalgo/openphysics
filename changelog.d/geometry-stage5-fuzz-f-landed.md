# Fixed

## English

- `simcase` docs: **check F of the 3D extrudes states the landed result** (stage 5, slice 2). On main with meshloom's fix for a facet point within rounding of a vertex, all 60 fuzz sets pass: 55 mesh and 5 are refused below the tolerance; seed 4, which failed with a meshloom `RefineError`, now meshes. [Validation](docs/packages/simcase/geometry_engine3d.md#validation).

## 한국어

- `simcase` 문서: **3D 압출의 검사 F가 반영된 결과를 적음**(5단계 슬라이스 2). 꼭짓점에서 반올림 범위 안의 facet 점에 대한 meshloom 수정이 들어간 main에서 퍼즈 집합 60개가 모두 통과합니다. 55개는 메시되고 5개는 허용 오차 미만으로 거부됩니다. meshloom `RefineError`로 실패하던 시드 4는 이제 메시됩니다. [검증](packages/simcase/geometry_engine3d.md#검증).
