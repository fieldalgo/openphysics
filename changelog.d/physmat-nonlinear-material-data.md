# Added

## English

- `physmat`: [Nonlinear material data](docs/packages/physmat/overview.md#nonlinear-material-data-sourced-refused-outside-the-sources-range): 16 typical 50 Hz magnetization curves of EN 10106 electrical steels (2500 to 10000 A/m, two producers each) and the Ogden constants of Treloar's natural rubber (entered wide), listed by `physmat.nonlinear_names()`; every evaluation outside the source's range raises `OutOfRange`. Flow curves, Mooney–Rivlin constants and the full steel curves are not entered (no two agreeing sources).

## 한국어

- `physmat`: [비선형 재료 데이터](packages/physmat/overview.md#비선형-재료-데이터-출처-있음-출처-범위-밖은-거부): EN 10106 전기강판의 50 Hz 전형 자화 곡선 16개(2500–10000 A/m, 등급마다 두 생산자)와 Treloar 천연고무의 Ogden 상수(넓음으로 입력)를 `physmat.nonlinear_names()`로 나열합니다. 출처 범위 밖의 계산은 모두 `OutOfRange`를 냅니다. 유동 곡선, Mooney–Rivlin 상수, 강판의 전체 곡선은 넣지 않았습니다(일치하는 두 출처 없음).
