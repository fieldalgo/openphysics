# Added

## English

- `physmat`: **Sourced electrical records and tungsten's electrical conductivity versus temperature.**
  - New records, listed by `physmat.electrical_names()`, give the electrical conductivity of copper, aluminum, gold, silver, tungsten, molybdenum, C26000 brass, AISI 304 stainless steel and Ti-6Al-4V at room temperature. Each value has a primary source, an independent second source and a class tolerance registered before any value was collected.
  - A printed resistivity converts exactly to S/m.
  - Relative permittivity and loss tangent are compared only at the same stated frequency, and loading refuses a pair at different frequencies. No permittivity or loss tangent entered in this release. Every attempted value not entered is kept with its reason. For three permittivities, one source's terms of use restrict copying its content, so no number from that source is copied.
  - `tungsten_vs_temperature` gains electrical conductivity (Desai et al. 1984, 200–3600 K). The second source is Hust & Lankford's resistivity with its tungsten correction term, which reproduces the report's own Fig. 5.3.7.
  - Every earlier record is unchanged. The public API pin now lists `electrical_names`.

  [Electrical and dielectric records](docs/packages/physmat/overview.md#electrical-and-dielectric-records-sourced-room-temperature).

## 한국어

- `physmat`: **출처가 있는 전기 레코드와 텅스텐 전기전도도의 온도 표 추가.**
  - `physmat.electrical_names()`가 나열하는 새 레코드는 상온의 전기전도도를 줍니다. 대상은 구리, 알루미늄, 금, 은, 텅스텐, 몰리브덴, C26000 황동, AISI 304 스테인리스강, Ti-6Al-4V입니다. 값마다 기본 출처, 독립된 두 번째 출처, 값을 모으기 전에 등록한 등급 허용오차가 있습니다.
  - 인쇄된 비저항은 S/m로 정확히 바꿉니다.
  - 비유전율과 손실 탄젠트는 같은 주파수를 밝힌 경우에만 비교하며, 주파수가 다른 쌍은 불러오기가 거부합니다. 이번에 들어간 비유전율·손실 탄젠트는 없습니다. 시도했으나 들어가지 않은 값은 모두 사유와 함께 남습니다. 비유전율 세 값은 출처 하나의 이용 약관이 내용 복제를 제한하므로, 그 출처의 수치는 복사하지 않습니다.
  - `tungsten_vs_temperature`에 전기전도도가 더해집니다(Desai 등 1984, 200–3600 K). 두 번째 출처는 텅스텐 보정 항을 넣은 Hust & Lankford 비저항이며, 보고서 자신의 Fig. 5.3.7을 재현합니다.
  - 이전 레코드는 모두 그대로입니다. 공개 API 고정 목록에 `electrical_names`가 더해집니다.

  [전기·유전 레코드](packages/physmat/overview.md#전기유전-레코드-출처-있음-상온).
