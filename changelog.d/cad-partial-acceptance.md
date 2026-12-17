# Added

## English

- **Pre-registered acceptance cases for CAD partial recompute (stage 7d-2).** Nineteen cases are fixed before any implementation, against the 7d-2 contract with the user's answers. PR1 to PR11 follow the contract's table, PR12 checks the request for a full recompute and PR13 a joule loop kept for the structure that reads it: after an edit, a run with the kept entries gives the full recompute's record byte for byte apart from run and measured, and its reuse record lists what was reused and what was recomputed. PX1 to PX6 add closed forms after an edit (series thermal resistance, the current of a bar, free expansion), a geometry edit recomputing everything, a material edit reusing the mesh and a no-op edit reusing every stage. A corpus test recomputes the closed forms; what depends on an open question is listed per case. [CAD partial recompute acceptance](docs/packages/simcase/cad_partial_acceptance.md).

## 한국어

- **CAD 부분 재계산(7d-2단계)의 수용 사례를 사전 등록했습니다.** 구현보다 먼저, 사용자의 답을 반영한 7d-2 계약에 맞춰 사례 19개를 정했습니다. PR1–PR11은 계약의 표를 따르고, PR12는 전체 재계산 요청을, PR13은 구조가 읽어서 보관되는 joule 루프를 봅니다: 편집 뒤 보관 항목으로 한 실행이 전체 재계산의 기록을 run과 measured 말고 바이트까지 그대로 내고, 재사용 기록이 무엇을 재사용하고 다시 계산했는지 적습니다. PX1–PX6은 편집 뒤의 닫힌 꼴(직렬 열저항, 막대 전류, 자유 팽창), 기하 편집이 모두 다시 계산하는 것, 재료 편집이 메시를 재사용하는 것, 값이 같은 편집이 모든 단계를 재사용하는 것을 더합니다. 모음 시험이 닫힌 꼴을 다시 세며, 열린 질문에 달린 것은 사례마다 적었습니다. [CAD 부분 재계산 수용 기준](packages/simcase/cad_partial_acceptance.md).
