# Added

## English

- `physmat`: hydrology units for `flow.richards2d` documents. The closed symbol list gains `day` (exactly 86400 s), on the `time` menu (study and table times); `cm` is on the `pressure_head` menu (and its `prescribed_` and `initial_` roles) and on `head_tolerance`; `mm/day`, `cm/day` and `m/day` are on `volumetric_flux` (`inward_volumetric_flux`), `rainfall_rate` and `saturated_hydraulic_conductivity`. `d` and `mm/d`, `cm/d`, `m/d` are refused by name with "write day" (`d` is also the deci prefix), and `d` stays free as the name of a geometry parameter. `day` is now a unit symbol, so a geometry parameter can no longer be named `day`. No existing unit or spelling changed.

## 한국어

- `physmat`: `flow.richards2d` 문서를 위한 수문 단위. 닫힌 기호 목록에 `day`(정확히 86400 s)가 더해져 `time` 메뉴(해석 시간과 표 시간)에 올라갑니다. `cm`는 `pressure_head` 메뉴(그 `prescribed_`, `initial_` 역할 포함)와 `head_tolerance`에, `mm/day`, `cm/day`, `m/day`는 `volumetric_flux`(`inward_volumetric_flux`), `rainfall_rate`, `saturated_hydraulic_conductivity`에 올라갑니다. `d`와 `mm/d`, `cm/d`, `m/d`는 "day로 쓰라"는 안내와 함께 이름으로 거부됩니다(`d`는 데시 접두어이기도 합니다). `d`는 형상 매개변수의 이름으로 계속 쓸 수 있습니다. `day`는 이제 단위 기호이므로 형상 매개변수의 이름으로 쓸 수 없습니다. 기존 단위와 표기는 바뀌지 않습니다.
