# Added

## English

- `meshloom`: an [acceptance record](docs/packages/meshloom/acceptance.md) grades the 3D plan's rows V1–V37 on main `0250f06ee`. The plan is amended (2026-12-21, no threshold or row changed) to decide meshloom's acceptance per input scope: version 1 (polyhedral and builder inputs) by every "yes" row except V20 and V34–V37, triangle-surface import by those five. Version 1: not accepted, because V30's published-wheel installs were not run; every other version-1 "yes" row is met. Import: not evaluated. V14's graded 1M cube takes 109.7 s, above its 60 s bound, at 0.81 GiB. New tests: V31's MSH round trip on meshloom's C2 and C3 meshes, V15's boundary-recovery counters against twice their first values, and a check that the record lists every row of the plan, in its scope, in both languages.

## 한국어

- `meshloom`: [수용 기록](packages/meshloom/acceptance.md)이 main `0250f06ee`에서 3D 계획의 V1–V37 행을 판정합니다. 계획을 고쳐(2026-12-21, 기준값과 행은 그대로) meshloom의 수용을 입력 범위마다 정합니다. 버전 1(다각형·builder 입력)은 V20과 V34–V37을 뺀 모든 "yes" 행으로, 삼각형 표면 import는 그 다섯 행으로 판정합니다. 버전 1: V30의 배포 휠 설치를 돌리지 않아 수용하지 않음이며, 버전 1의 다른 "yes" 행은 모두 충족입니다. import: 평가하지 않음. V14의 등급 1M 정육면체는 109.7 s로 60 s 한도를 넘고, 메모리는 0.81 GiB입니다. 새 시험: meshloom의 C2·C3 메시로 V31 MSH 왕복, 처음 값의 두 배와 비교하는 V15 경계 복원 카운터, 기록이 두 언어 모두에서 계획의 모든 행을 나열하는지 확인하는 검사.
