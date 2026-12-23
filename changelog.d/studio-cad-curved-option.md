# Added

## English

- Studio: **the study option for curved edges** (contract version 16 section 17.1, a draft).
  - A structural or thermo-structural study at second order can take *Curve the edges along round faces*, which writes `"element_shape": "curved"`.
  - Its note says where curved edges help, the curve tolerance to give (12 pieces to a circle), the cost measured on public parts, and that a face too coarsely meshed keeps straight edges.
  - A second-order study with straight edges whose curved faces carry conditions is offered the option.
  - Going back to first order clears the key; a change between the structural kinds keeps it. [Workspace](docs/packages/simcase/workspace.md#element-order-of-a-structural-study-version-16).

## 한국어

- Studio: **휘어진 모서리의 스터디 선택**(계약 버전 16 17.1절, 초안).
  - 2차의 구조와 열-구조 스터디는 *둥근 면을 따라 모서리 휘기*를 고를 수 있고, 그러면 `"element_shape": "curved"`를 씁니다.
  - 그 안내는 휘어진 모서리가 도움이 되는 곳, 줄 곡면 허용 오차(원 하나에 12조각), 공개 부품에서 잰 비용, 메시가 너무 거친 면은 곧은 모서리로 남는다는 것을 알립니다.
  - 조건이 있는 곡면을 가진 곧은 모서리의 2차 스터디에는 이 선택을 권합니다.
  - 1차로 되돌리면 키가 지워지고, 구조 종류 사이를 바꾸면 남습니다. [작업 공간](packages/simcase/workspace.md#구조-스터디의-요소-차수버전-16).
