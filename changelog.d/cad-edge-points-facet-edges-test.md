# Changed

## English

- CAD worker tests: **every edge point is checked to be an edge of a facet** (contract version 16 section 17.2), for the holed plate, the flip-chip package and the box whose top a circle splits. The rule also takes every segment of a curved model edge between two PLC vertices, without checking it against the facets. Those segments are the pieces of the edges' samples as the faces' triangulations keep them, so none of them is missing from the facets. Across the 40 corpus documents that mesh, no edge point lies outside the facets' edges.

## 한국어

- CAD 작업기 시험: **모서리 점마다 facet의 모서리인지 확인합니다**(계약 버전 16 17.2절). 대상은 구멍 뚫린 판, flip-chip 패키지, 윗면을 원으로 나눈 상자입니다. 규칙은 PLC 꼭짓점 사이의 굽은 모델 모서리 조각도 facet과 맞춰 보지 않고 모두 가져갑니다. 그 조각들은 면의 삼각분할이 지니는 모서리 표본 조각 그대로라서 facet에 없는 것이 없습니다. 메시가 되는 말뭉치 문서 40개에서도 facet 모서리 밖의 모서리 점은 하나도 없었습니다.
