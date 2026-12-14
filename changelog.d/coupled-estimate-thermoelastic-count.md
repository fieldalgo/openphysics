# Changed

## English

- `simcase.studio`: **a coupled thermo-elastic study's estimate assumes 6 iterations per interval, as measured, or 9 over a coupled Joule heat study.** The typical count of a `thermo_structural` study with `coupling.thermoelastic` over a transient heat study is now 6 per interval, measured on steel free to expand at the default relaxation. When its heat study is also a coupled `joule` it is 9, the larger of the two loops. A `thermo_structural` study whose only coupling is a transient coupled `joule` heat study takes that study's 9 per interval; a steady one keeps 5.

## 한국어

- `simcase.studio`: **연성 열탄성 스터디의 추정은 측정한 대로 구간마다 반복 6번, 연성 Joule 열 스터디 위에서는 9번을 가정합니다.** 과도 열 스터디 위에서 `coupling.thermoelastic`을 켠 `thermo_structural` 스터디의 대표 반복 수는 이제 구간마다 6입니다. 기본 감쇠에서 자유 팽창하는 강철로 측정한 값입니다. 열 스터디가 연성 `joule`이기도 하면 두 반복 중 큰 쪽인 9입니다. 연성이 과도 연성 `joule` 열 스터디뿐인 `thermo_structural` 스터디는 그 스터디의 구간당 9를 따르고, 정상인 경우는 5를 유지합니다.
