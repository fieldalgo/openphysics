# Added

## English

- `physmat`: **electrical conductivity versus temperature for copper and aluminum.** `copper_vs_temperature` and `aluminum_vs_temperature` gain `electrical_conductivity` from the printed resistivity of Matula (1979; copper, 150–1357.6 K) and Desai, James and Ho (1984; aluminum, 150–933.52 K). σ = 1/ρ, with ρ linear in temperature between the printed points; outside them `OutOfRange`. The second source is Hust and Lankford's resistivity equation at RRR 100 (partly dependent): largest spread 4.48 % (copper) and 6.51 % (aluminum), inside the 10 % class tolerance registered before the comparison. The equation is evaluated with the exponent P₂ − P₄. As printed, it gives a constant resistivity that contradicts the report's own figures, and the first comparison with it failed at 199 %. This reading was chosen after that failure and is labelled post hoc. [Temperature tables](docs/packages/physmat/overview.md#temperature-tables-sourced-linear-not-extrapolated).

## 한국어

- `physmat`: **구리와 알루미늄의 온도별 전기전도도를 더합니다.** `copper_vs_temperature`와 `aluminum_vs_temperature`에 Matula(1979; 구리, 150–1357.6 K)와 Desai, James, Ho(1984; 알루미늄, 150–933.52 K)의 인쇄된 비저항으로 `electrical_conductivity`를 더합니다. σ = 1/ρ이고, 인쇄된 점 사이에서 ρ가 온도에 선형이며, 범위 밖은 `OutOfRange`입니다. 두 번째 출처는 RRR 100의 Hust–Lankford 비저항 식입니다(일부 종속). 가장 큰 차이는 구리 4.48 %, 알루미늄 6.51 %로, 비교 전에 등록한 등급 허용오차 10 % 안입니다. 이 식은 지수 P₂ − P₄로 계산합니다. 인쇄된 대로는 비저항이 일정해 보고서 자신의 그림과 어긋나고, 그 식으로 한 첫 비교는 199 %로 실패했습니다. 이 읽기는 그 실패 뒤에 정했으므로 post hoc로 표시합니다. [온도 표](packages/physmat/overview.md#온도-표-출처-있음-선형-외삽-없음).
