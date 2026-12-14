# Added

## English

- Studio: **CAD version 14 refusals in English and Korean** (stage 7b, Studio side): temperature tables (shape, points, temperatures and values out of range or out of order), a study's coupling (where it is taken, its fields, their types and ranges), a temperature reached outside a table, a table in a study that solves no temperature, a reference temperature outside the thermal expansion table, a coupled solve that does not converge, and a heat capacity at constant strain that is not positive. [Workspace](docs/packages/simcase/workspace.md#temperature-tables-and-coupled-solves-version-14).
- Studio: **temperature tables of material properties** (version 14): the electrical conductivity, Young's modulus and thermal expansion of a material are edited as a grid of K and value with a plot, applied as one history entry or replaced by a number; a property that holds a table is left alone by Apply on the material's other properties. [Workspace](docs/packages/simcase/workspace.md#temperature-tables-and-coupled-solves-version-14).
- Studio: **the coupling of a Joule or thermo-structural study** (version 14): temperature tolerance, iteration limit and relaxation, and the thermoelastic heat of a thermo-structural study, written without the fields at their defaults and checked as the reader words them, with notices where a coupling has no effect (no conductivity table in use, thermoelastic heat over the steady heat). [Workspace](docs/packages/simcase/workspace.md#temperature-tables-and-coupled-solves-version-14).
- Studio: **the results of coupled runs** (version 14): the iteration history of a coupled Joule or thermo-elastic solve (per iteration, or per time step with its count), the thermoelastic heat of each body per time step, and the range of the thermal strain; `cad-joule-v3` and `cad-structural-v3` records are study runs of their kind, read in the families of version 13. [Workspace](docs/packages/simcase/workspace.md#temperature-tables-and-coupled-solves-version-14).

## 한국어

- Studio: **CAD 버전 14 거부의 영어·한국어 문구**(7b단계의 Studio 부분): 온도 표(형태, 점, 범위나 순서를 벗어난 온도와 값), 스터디의 연성(쓸 수 있는 곳, 항목, 형식과 범위), 표 밖에 이른 온도, 온도를 풀지 않는 스터디의 표, 열팽창 계수 표 밖의 기준 온도, 수렴하지 않은 연성 해석, 양수가 아닌 변형률 일정 열용량. [작업 공간](packages/simcase/workspace.md#온도-표와-연성-해석버전-14).
- Studio: **재료 속성의 온도 표**(버전 14): 재료의 전기 전도율, 영률, 열팽창 계수를 K와 값의 격자와 그래프로 편집하고, 하나의 기록 항목으로 적용하거나 수로 바꿉니다. 표인 속성은 재료의 다른 속성에 대한 적용이 건드리지 않습니다. [작업 공간](packages/simcase/workspace.md#온도-표와-연성-해석버전-14).
- Studio: **줄 발열·열-구조 스터디의 연성**(버전 14): 온도 허용 오차, 반복 한도, 완화 계수와 열-구조 스터디의 열탄성 발열. 기본값인 항목은 쓰지 않고 리더와 같은 문구로 검사하며, 연성이 효과 없는 곳(쓰이는 전도율 표 없음, 정상 열 위의 열탄성 발열)을 알립니다. [작업 공간](packages/simcase/workspace.md#온도-표와-연성-해석버전-14).
- Studio: **연성 실행의 결과**(버전 14): 연성 줄 발열·열탄성 해석의 반복 이력(반복마다, 또는 시간 단계마다 반복 수와 함께), 바디별 시간 단계마다의 열탄성 발열, 열변형률 범위. `cad-joule-v3`, `cad-structural-v3` 기록은 버전 13의 같은 계열로 읽어 그 종류의 스터디 실행이 됩니다. [작업 공간](packages/simcase/workspace.md#온도-표와-연성-해석버전-14).
