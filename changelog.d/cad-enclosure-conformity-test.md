# Added

## English

- Tests: **a part inside an enclosing air or fluid body shares its faces conformally.** `test_cad_enclosure_conformity.py` replays and meshes nine such documents through the CAD mesh route: a cube in an air box (an extrusion cut, and a boolean cut by a copy of the cube), a cube in an air sphere, two cubes in one box, a cube standing on the box's floor, a cylinder in a box, the fluid core of a pipe, and a sphere in a spherical shell (by revolves, and by a boolean). In each the worker lists the contact with its exact area, the contact facets are shared by both bodies, and the mesh faces between the two regions carry exactly the contact's area. Overlapping bodies are refused with `CAD_MESH_UNSUPPORTED` (`overlap`). The tests need the pinned CAD worker and are skipped without it.

## 한국어

- 시험: **둘러싼 공기나 유체 바디 안의 부품이 면을 어긋남 없이 공유합니다.** `test_cad_enclosure_conformity.py`가 그런 문서 9개를 CAD 메시 경로로 재생하고 메시합니다. 공기 상자 안의 정육면체(돌출 잘라내기, 그리고 정육면체 사본으로 하는 불리언 잘라내기), 공기 구 안의 정육면체, 한 상자 안의 정육면체 두 개, 상자 바닥에 놓인 정육면체, 상자 안의 원기둥, 관의 유체 심, 구 껍질 안의 구(회전, 그리고 불리언)입니다. 모든 경우에 worker가 접촉을 정확한 면적과 함께 내고, 접촉 facet을 두 바디가 공유하며, 두 영역 사이의 메시 면이 접촉 면적을 정확히 가집니다. 겹치는 바디는 `CAD_MESH_UNSUPPORTED`(`overlap`)로 거부됩니다. 이 시험은 고정된 CAD worker가 필요하고 없으면 건너뜁니다.
