# Fixed

## English

- `thermoelectric.steady3d` and `thermoelectric.transient3d`: an electrical conductivity written as a physmat record (`"electrical_conductivity": "physmat:copper_vs_temperature"`, also `aluminum_vs_temperature` and `tungsten_vs_temperature`) is now read as the record gives it, with 1/sigma linear between the printed points, as the Joule kinds read it. In 0.0.2 these two kinds read sigma itself as linear between the points: exact at the points and too high between them, by as much as 1.6 % for copper (at 450 K), 5.3 % for aluminum (at 175 K) and 3.4 % for tungsten (at 350 K). A result of 0.0.2 with such a record was therefore too hot at a given voltage and too cold at a given current: for a copper bar with both ends at 300 K, the temperature rise was 0.49 % too high at a voltage that heats it to 350 K, and 1.9 % too low at a current that heats it to 469 K. Tables typed into a document, thermal conductivity records and all other document types are unchanged. See [temperature tables of the thermoelectric documents](docs/packages/simcase/thermoelectric3d.md#temperature-tables).

## 한국어

- `thermoelectric.steady3d`, `thermoelectric.transient3d`: 전기 전도도를 physmat 기록으로 적으면(`"electrical_conductivity": "physmat:copper_vs_temperature"`, `aluminum_vs_temperature`, `tungsten_vs_temperature`도 같음) 이제 기록이 정한 대로, 곧 Joule 종류처럼 1/σ가 인쇄된 점 사이에서 직선이 되게 읽습니다. 0.0.2에서는 이 두 종류가 σ 자체를 점 사이에서 직선으로 읽었습니다. 점에서는 정확하고 점 사이에서는 높았으며, 그 차이는 구리 최대 1.6 %(450 K), 알루미늄 최대 5.3 %(175 K), 텅스텐 최대 3.4 %(350 K)입니다. 그래서 이런 기록을 쓴 0.0.2의 결과는 전압을 주면 실제보다 뜨겁고 전류를 주면 실제보다 차가웠습니다. 양끝이 300 K인 구리 막대에서, 350 K까지 올리는 전압에서는 온도 상승이 0.49 % 높았고 469 K까지 올리는 전류에서는 1.9 % 낮았습니다. 문서에 직접 적은 표, 열전도도 기록, 다른 문서 유형은 바뀌지 않습니다. [열전 문서의 온도 표](packages/simcase/thermoelectric3d.md#온도-표)를 보십시오.
