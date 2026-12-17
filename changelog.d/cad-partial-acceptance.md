# Added

## English

- **Pre-registered acceptance cases for CAD partial recompute (stage 7d-2).** Eight cases, PR1 to PR8, are fixed before the 7d-2 contract and any implementation. They check that a partial recompute after one part's edit gives the full recompute's record, that results after the edit match closed forms (series thermal resistance, the current of a bar), and that the record says what was reused and what was recomputed, including the fallback to a full recompute. A corpus test recomputes the closed forms; what the contract must still decide is listed per case. [CAD partial recompute acceptance](docs/packages/simcase/cad_partial_acceptance.md).

## 한국어

- **CAD 부분 재계산(7d-2단계)의 수용 사례를 사전 등록했습니다.** 7d-2 계약과 구현보다 먼저 사례 8개(PR1–PR8)를 정했습니다. 한 부품을 편집한 뒤의 부분 재계산이 전체 재계산의 기록을 내는지, 편집한 뒤의 결과가 닫힌 꼴(직렬 열저항, 막대 전류)과 맞는지, 무엇을 재사용하고 다시 계산했는지(전체 재계산으로 돌아가는 경우 포함)를 기록하는지 봅니다. 모음 시험이 닫힌 꼴을 다시 세며, 계약이 아직 정해야 할 것은 사례마다 적었습니다. [CAD 부분 재계산 수용 기준](packages/simcase/cad_partial_acceptance.md).
