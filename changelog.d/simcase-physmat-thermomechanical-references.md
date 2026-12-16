# Added

## English

- Steady heat documents can name physmat's sourced thermal and mechanical materials, for example `"physmat:copper"` or `"physmat:fr4_through_thickness"`. The result equals the same document with the conductivity typed into a local material, bit for bit. The summary shows each value with its reference temperature and relative uncertainty. A document that needs optical data refuses these materials by name, because they have no optical model. [Usage](docs/packages/simcase/thermal_regions2d.md).

## 한국어

- 정상 열전도 문서에서 physmat의 출처 있는 열·기계 재료를 `"physmat:copper"`, `"physmat:fr4_through_thickness"`처럼 쓸 수 있습니다. 같은 전도도를 로컬 재료에 직접 적은 문서와 결과가 비트 단위로 같고, summary에는 값마다 기준 온도와 상대 불확도가 나옵니다. 광학 데이터가 필요한 문서는 광학 모델이 없는 이 재료를 이름을 밝혀 거부합니다. [사용법](packages/simcase/thermal_regions2d.md).
