# Added

## English

- `simcase` tests: **the cases of studies that list their bodies where two listed bodies meet through a left-out
  one**, registered before the fix and passed by it: two blocks not bonded to each other, each bonded to a plate the study leaves out,
  must each behave as one block alone (strain energy and natural frequencies), an unloaded held block must not move,
  also when the two meet at one point only, each body must give at rounding what the study listing it alone gives on the same model (also for four blocks meeting along one edge), and studies the fix does not touch keep main's records.
  [Acceptance](docs/packages/simcase/cad_listed_split_acceptance.md).

## 한국어

- `simcase` 시험: **나열한 두 바디가 빠진 바디를 거쳐 만나는, 바디를 나열한 스터디의 사례**를 고치기 전에
  등록했고 고친 판이 통과합니다. 스터디가 빼는 판에 저마다 붙고 서로는 붙지 않은 두 블록은 저마다 한 블록 단독처럼 행동해야 하고(변형
  에너지와 고유진동수), 잡히고 하중 없는 블록은 둘이 한 점에서만 만나도 움직이지 않아야 하고, 바디마다 같은 모델에서 그 바디만 나열한 스터디의 답을 반올림까지 주어야 하며(한 모서리에서 만나는 네 블록도), 고침이 건드리지 않는
  스터디는 main의 기록을 지킵니다. [수용 기준](packages/simcase/cad_listed_split_acceptance.md).
