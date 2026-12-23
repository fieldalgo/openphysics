# Added

## English

- `simcase` Studio: **the server side of a study's contact pairs** (version 16 section 18.2.1), ready for the worker's `--contact-pairs`. When the pairs are on (`cad_structure.CONTACT_PAIRS`, off until the worker gives them), a study that lists its bodies asks the worker for each contact facet's pair of faces. Each contact triangle's pair is kept beside the mesh, not in its key, and a mesh kept without the pairs is made again. A listed body's face gets the triangles a left-out body covers, so a support or load there acts on that part too. The interface, anchor and triangle checks read "exposed or covered only by left-out bodies", decided by the pairs. Without the pairs nothing changes.

## 한국어

- `simcase` Studio: **연구의 접촉 쌍을 다루는 서버 쪽**(버전 16 18.2.1절)이 작업기의 `--contact-pairs`를 기다리며 준비되었습니다. 쌍이 켜지면(`cad_structure.CONTACT_PAIRS`, 작업기가 줄 때까지 꺼짐) 바디를 나열한 연구는 작업기에 접촉 면 조각마다의 면 쌍을 요청합니다. 접촉 삼각형마다의 쌍은 메시 곁에 두고 메시 키에는 넣지 않으며, 쌍 없이 보관된 메시는 다시 만듭니다. 빠진 바디가 덮은 삼각형은 나열한 바디의 면에 주어지므로, 그 면의 지지나 하중이 그 부분에도 작용합니다. 접촉면, 고정, 삼각형 점검은 쌍으로 정한 "노출되었거나 빠진 바디만 덮은" 면적을 읽습니다. 쌍이 없으면 바뀌는 것이 없습니다.
