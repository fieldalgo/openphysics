# Added

## English

- `physmat`: **static relative permittivity of liquid water, 10–90 °C.** `liquid_water_vs_temperature` gains `relative_permittivity` from Malmberg & Maryott (NBS, 1956), compared with independent bridge measurements printed in *J. Phys. Chem. Ref. Data* 24, 33 (1995): the largest spread is 0.20 % over ten temperatures, against a class tolerance of 0.5 %. It is the static value: it gives no loss and does not hold at microwave frequencies. The table is refused outside 283.15–363.15 K, and no simulation document reads it. Existing data files are byte-identical. [Fluids at 1 atm](docs/packages/physmat/overview.md#fluids-at-1-atm).

## 한국어

- `physmat`: **액체 물의 정적 비유전율, 10–90 °C.** `liquid_water_vs_temperature`에 `relative_permittivity`를 더합니다. 값은 Malmberg & Maryott(NBS, 1956)이며, *J. Phys. Chem. Ref. Data* 24, 33 (1995)에 실린 독립 브리지 측정과 비교했습니다. 온도 열 곳에서 최대 차이는 0.20 %이고 등급 허용 오차는 0.5 %입니다. 정적 값이라 손실은 주지 않으며, 마이크로파 주파수에서는 성립하지 않습니다. 283.15–363.15 K 밖은 거부하고, 이 표를 읽는 시뮬레이션 문서는 없습니다. 기존 데이터 파일은 바이트 단위로 같습니다. [1 atm 유체](packages/physmat/overview.md#1-atm-유체).
