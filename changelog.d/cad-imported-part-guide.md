# Added

## English

- Studio CAD: a [guide](docs/packages/simcase/cad_imported_part_guide.md) that takes an imported STEP file of a chip package to junction temperature and warpage, and checks them by heat balance, a second element size and an independent reference (at 0.25 mm the temperature is 0.6 % and the warpage 5.9 % below CalculiX). It says why the default element size must not be kept for thin parts. New tests hold an imported two-layer strip to Timoshenko and an imported tube under pressure to Lamé.

## 한국어

- Studio CAD: 가져온 칩 패키지 STEP 파일로 접합 온도와 휨을 구하고, 열수지, 두 번째 요소 크기, 독립 참조로 확인하는 [안내](packages/simcase/cad_imported_part_guide.md)를 추가했습니다(0.25 mm에서 온도는 CalculiX보다 0.6 %, 휨은 5.9 % 작음). 얇은 부품에서 기본 요소 크기를 그대로 쓰면 안 되는 이유도 적었습니다. 새 시험은 가져온 두 층 띠를 Timoshenko와, 압력을 받는 가져온 관을 Lamé와 비교합니다.
