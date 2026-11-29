# Changed

## English

- `simcase`: a material record's temperature-dependent `electrical_conductivity` (the `linear_resistivity` model) is now read by `joule.transient3d` as well as `joule.temperature2d`; the other kinds refuse it as before, and the refusal names both kinds ("… which only joule.temperature2d and joule.transient3d have; give one constant value such as "2 S/m""). [Electric and Joule heating documents](docs/packages/simcase/electric_joule.md).

## 한국어

- `simcase`: 재료 레코드의 온도 의존 `electrical_conductivity`(`linear_resistivity` 모델)를 이제 `joule.temperature2d`와 함께 `joule.transient3d`도 읽습니다. 다른 종류는 전과 같이 거부하며 거부 문구가 두 종류를 모두 밝힙니다("… which only joule.temperature2d and joule.transient3d have; give one constant value such as "2 S/m""). [전기전도·Joule heating 문서](packages/simcase/electric_joule.md).
