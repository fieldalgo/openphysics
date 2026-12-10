# Added

## English

- Docs: **the planned CAD document version 8 contract** for the second part of stage 5 of Studio CAD (5b). It adds a `shell` feature that hollows a body inward to a constant wall, leaving chosen faces open; a `pattern` feature that repeats extrude, revolve and hole features of a body along a line, about an axis or in a mirror plane, each copy applied with its feature's own operation (copies 1 to count − 1, at most 64 per pattern and 256 applications per document); and a `draft` feature that tilts faces about their line with a neutral plane. It gives directions and axes by a plane or a face, references for every copy's faces and every inner wall, change records that carry conditions through edits copy by copy, the `CAD_SHELL`, `CAD_PATTERN` and `CAD_DRAFT` refusals, a lattice for faces on cones, an estimate before meshing for thin walls, worker protocol 7, the upgrade from version 7 and which files each implementation track owns. Studio does not read or write version 8 yet. [CAD document version 8](docs/packages/simcase/cad_document_v8.md).

## 한국어

- 문서: Studio CAD 5단계 두 번째 부분(5b)을 위한 **계획된 CAD 문서 버전 8 계약**을 적었습니다. 고른 면을 열어 둔 채 바디를 안쪽으로 일정한 벽 두께만큼 파내는 `shell` 피처, 바디의 돌출·회전·구멍 피처를 직선을 따라, 축을 돌아, 또는 대칭 평면에 반복하고 사본마다 그 피처의 연산을 적용하는 `pattern` 피처(사본 1부터 count − 1까지, 패턴당 64개, 문서당 적용 256회까지), 면을 중립면과 만나는 선을 축으로 기울이는 `draft` 피처를 더합니다. 평면이나 면으로 주는 방향과 축, 모든 사본의 면과 모든 안쪽 벽의 참조, 편집 때 조건을 사본마다 옮기는 변경 기록, `CAD_SHELL`·`CAD_PATTERN`·`CAD_DRAFT` 거부, 원뿔 위 면의 격자, 얇은 벽의 메시 전 추정, 작업기 프로토콜 7, 버전 7에서 올리기, 구현 갈래별로 맡는 파일도 정합니다. Studio는 아직 버전 8을 읽거나 쓰지 않습니다. [CAD 문서 버전 8](packages/simcase/cad_document_v8.md).
