# Added

## English

- `simcase` tests: **the cases of studies that list their bodies where two listed bodies meet through a left-out
  one**, registered before the fix and passed by it: two blocks not bonded to each other, each bonded to a plate the study leaves out,
  must each behave as one block alone (strain energy and natural frequencies), an unloaded held block must not move,
  also when the two meet at one point only, each body must give at rounding what the study listing it alone gives on the same model (also for four blocks meeting along one edge), and studies the fix does not touch keep main's records.
  [Acceptance](docs/packages/simcase/cad_listed_split_acceptance.md).
- `simcase` tests: **the wrapped pair, cases LS7 to LS9**, registered before their fix and passed by it: two blocks separated from each
  other and wrapped on two sides by a third body bonded to both must solve at sizes where today's server refuses the
  run (`CAD_HEAT`, tetrahedral mesh contract violated), with the temperature difference, the opening under a pull, the
  strain energy and the natural frequencies of an independent solver that splits only their shared face, and bonded
  they must give the bonded answer, far from it. [Acceptance](docs/packages/simcase/cad_listed_split_acceptance.md).
- `simcase` tests: **case LS10**, registered before its fix and passed by it: a thermo-structural study that lists its bodies, whose
  heat the coarse mesh joins across a separated pair, must give the pair's `W-SEPARATED-COARSE` as its heat run does,
  exactly when the share of the pair's face measured on that mesh is above 10 %, and none on a fine mesh.
  [Acceptance](docs/packages/simcase/cad_listed_split_acceptance.md).

## 한국어

- `simcase` 시험: **나열한 두 바디가 빠진 바디를 거쳐 만나는, 바디를 나열한 스터디의 사례**를 고치기 전에
  등록했고 고친 판이 통과합니다. 스터디가 빼는 판에 저마다 붙고 서로는 붙지 않은 두 블록은 저마다 한 블록 단독처럼 행동해야 하고(변형
  에너지와 고유진동수), 잡히고 하중 없는 블록은 둘이 한 점에서만 만나도 움직이지 않아야 하고, 바디마다 같은 모델에서 그 바디만 나열한 스터디의 답을 반올림까지 주어야 하며(한 모서리에서 만나는 네 블록도), 고침이 건드리지 않는
  스터디는 main의 기록을 지킵니다. [수용 기준](packages/simcase/cad_listed_split_acceptance.md).
- `simcase` 시험: **감싼 짝, 사례 LS7–LS9**, 고치기 전에 등록했고 고친 판이 통과합니다: 서로 떨어지고 둘 다와 붙은 셋째 바디가 두 면에서
  감싼 두 블록은, 지금 서버가 실행을 거절하는(`CAD_HEAT`, tetrahedral mesh contract violated) 크기에서 풀려야 하고, 함께
  쓰는 면만 가르는 독립 풀이기의 온도 차이, 당길 때의 벌어짐, 변형 에너지, 고유진동수를 주어야 하며, 붙이면 그와 멀리
  떨어진 붙인 답을 주어야 합니다. [수용 기준](packages/simcase/cad_listed_split_acceptance.md).
- `simcase` 시험: **사례 LS10**, 고치기 전에 등록했고 고친 판이 통과합니다: 거친 메시가 떨어진 짝을 건너 열을 잇는, 바디를 나열한 열-구조 스터디는
  그 열 실행처럼 짝의 `W-SEPARATED-COARSE`를, 그 메시에서 잰 짝의 면의 몫이 10 %보다 클 때에만 내야 하고, 고운 메시에서는
  내지 않아야 합니다. [수용 기준](packages/simcase/cad_listed_split_acceptance.md).
