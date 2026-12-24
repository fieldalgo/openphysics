# Added

## English

- `simcase`: `thermal.phase_change2d` and `thermal.phase_change3d` warn about three slips in a phase-change record. A phase's `volumetric_heat_capacity` outside 1e5 to 1e7 J/(m^3 K) gives `W-MAGNITUDE`, and so does a `volumetric_latent_heat` outside 2e6 to 2e10 J/m^3 (0 passes): a value per mass written per volume. Every absolute temperature of the document written in K or mK below 150 K gives `W-CELSIUS-AS-KELVIN`, whatever the other temperatures are; each value of a list per study time is checked. These are warnings: they are acknowledged on the value, and `--strict` exits 3 while one is open. The document-wide `W-CELSIUS-AS-KELVIN` adds none at a path where the kind warned. The shipped `phase_change_neumann_strip` example accepts its nondimensional latent heat of 10 J/m^3 on the value.

## 한국어

- `simcase`: `thermal.phase_change2d`와 `thermal.phase_change3d`가 상변화 기록의 실수 세 가지를 경고합니다. 상의 `volumetric_heat_capacity`가 1e5~1e7 J/(m^3 K) 밖이면 `W-MAGNITUDE`를 냅니다. `volumetric_latent_heat`가 2e6~2e10 J/m^3 밖일 때도 같습니다(0은 통과). 질량당 값을 부피당 자리에 쓴 경우입니다. 문서에서 K나 mK로 쓴 절대 온도가 150 K 미만이면 다른 온도와 상관없이 `W-CELSIUS-AS-KELVIN`을 내며, 연구 시각마다 주는 목록은 값 하나하나를 봅니다. 모두 경고이므로 값 옆에서 인정하며, 열린 경고가 있으면 `--strict`는 3으로 끝납니다. 종류가 경고한 경로에는 문서 전체의 `W-CELSIUS-AS-KELVIN`이 경고를 더하지 않습니다. 배포 예제 `phase_change_neumann_strip`은 무차원 잠열 10 J/m^3을 값 옆에서 인정합니다.
