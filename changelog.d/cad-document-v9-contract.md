# Added

## English

- Docs: **the planned CAD document version 9 contract** for the third part of stage 5 of Studio CAD (5c). It adds a `sweep` feature that moves a closed profile along a tangent chain of lines and arcs or along a helix (pitch, turns, hand), and a `loft` feature through two to sixteen closed sections, ruled between two and smooth through three or more. It fixes how readers check a path chain and sections from IDs alone, references for sweep and loft walls and caps, change records through path and section edits, the `CAD_SWEEP` and `CAD_LOFT` refusals, and meshing rules: per-row point counts and graded rows on cones the model makes (tori and free-form faces keep the version 6 sampling), cone deviation and area bounds derived from the size and curvature, a default curve tolerance of 0.1 mm on curved faces, locked lattice samples on thin walls, and a time estimate before meshing. It also sets worker protocol 8, the upgrade from version 8 and which files each implementation track owns. Studio does not read or write version 9 yet. [CAD document version 9](docs/packages/simcase/cad_document_v9.md).

## 한국어

- 문서: Studio CAD 5단계 세 번째 부분(5c)을 위한 **계획된 CAD 문서 버전 9 계약**을 적었습니다. 닫힌 프로필을 접선으로 이어진 직선·원호 경로나 나선(피치, 회전 수, 손잡이 방향)을 따라 옮기는 `sweep` 피처와, 닫힌 단면 2–16개를 잇는 `loft` 피처를 더합니다. 단면이 둘이면 직선으로 잇고 셋 이상이면 매끈하게 잇습니다. 리더가 ID만으로 경로 체인과 단면을 검사하는 방법, 스윕·로프트 벽과 캡의 참조, 경로와 단면 편집 때의 변경 기록, `CAD_SWEEP`·`CAD_LOFT` 거부, 메시 규칙도 정합니다. 메시 규칙은 모델이 만든 원뿔의 줄별 점 수와 줄 간격(토러스와 자유 곡면은 버전 6 표본 유지), 크기와 곡률에서 유도한 원뿔 편차·면적 상한, 곡면의 기본 곡선 허용오차 0.1 mm, 얇은 벽의 잠근 격자 표본, 메시 전 시간 추정입니다. 작업기 프로토콜 8, 버전 8에서 올리기, 구현 갈래별로 맡는 파일도 정합니다. Studio는 아직 버전 9를 읽거나 쓰지 않습니다. [CAD 문서 버전 9](packages/simcase/cad_document_v9.md).
