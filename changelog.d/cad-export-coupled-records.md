# Fixed

## English

- Studio CAD: **a coupled run's record (`cad-joule-v3`, `cad-structural-v3`) exports as the summary and time-series CSV, VTU, MSH and the reproduction bundle.** Every export refused it as CAD_EXPORT "This is not a CAD run record.", because the record kinds the exports accept stopped at version 13's. A thermo-structural record with the thermoelastic heat coupled keeps its displacement and stresses at every saved time; VTU now writes each saved time's fields (the stresses failed with a TypeError before), as it does for the temperature.

## 한국어

- Studio CAD: **연성 실행의 기록(`cad-joule-v3`, `cad-structural-v3`)을 summary·time series CSV, VTU, MSH, 재현 번들로 내보낼 수 있습니다.** 내보내기가 받는 기록 종류가 버전 13에서 멈춰 있어서, 모든 내보내기가 CAD_EXPORT "This is not a CAD run record."로 거부했습니다. thermoelastic 열이 연성된 thermo-structural 기록은 변위와 응력을 저장한 시각마다 가지고 있습니다. 이제 VTU가 온도처럼 각 저장 시각의 필드를 씁니다(전에는 응력에서 TypeError가 났습니다).
