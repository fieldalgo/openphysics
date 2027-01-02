# physmat.units — 물리량 등록부와 정확한 단위 변환기

[English](../../../../../packages/physmat/units.md) | **한국어**

[문서 홈](../../index.md)

상태: **OpenPhysics 단위·이름 규칙의 첫 단계와, 문서 리더에 필요한 등록부 항목과 변환 함수.**
`physmat.units`는 물리량 등록부와,
사람이 쓴 단위를 SI로 바꾸는 단 하나의 변환기를 담습니다. **`simcase`가 이 모듈을 부릅니다**: 형식 0.3
읽기([문서 형식 0.3](../simcase/document_format.md))이며, 모든 `simcase` 문서 종류와 Studio가 이 읽기로 문서를
읽습니다. physmat의 다른 함수는 이 등록부의 이름으로 SI 값을 받습니다([physmat 개요](overview.md#si-인수): 진공
파장은 m, 온도는 K, Ciddor 공기 조건은 K, Pa, 몰분율). `galerkin`과 `sipi`는 아직 부르지 않고 이후 규칙 단계에서
바뀔 때까지 지금의 키 이름과 단위를 그대로 씁니다. 이 모듈은 Python 표준
라이브러리만 씁니다.

```python
from physmat.units import q, q_array, convert, convert_array, convert_complex

q("200 GPa", "youngs_modulus")                   # 200000000000.0  (Pa)
q("200000 MPa", "youngs_modulus")                # the same double
q("25 degC", "ambient_temperature")              # 298.15  (K)
q("5 kW/(m^2 K)", "thermal_contact_conductance")  # 5000.0 (W/(m² K))
q("12 ppm/K", "linear_expansion_coefficient")    # 1.2e-05  (1/K)
q("220 ㎚", "length")                             # 2.2e-07  (m)
q(0.3, "poisson_ratio")                          # a bare number: dimensionless quantities only
q_array({"unit": "nm", "values": [1500, 1550]}, "vacuum_wavelength")   # [1.5e-06, 1.55e-06]
q("1550 THz", "vacuum_wavelength")               # UnitError E-UNIT-DIMENSION: Did you mean frequency?

q("10 mPa", "gauge_pressure")                    # UnitError E-UNIT-NOT-ACCEPTED: millipascal
convert("10 mPa", "gauge_pressure").error        # the same diagnostic, returned instead of raised
convert("30 deg", "minimum_angle").number_text   # "30": the number as written, beside the SI value

convert_array({"unit": "nm", "values": [1500, -1]}, "vacuum_wavelength")    # every entry's diagnostics
convert_complex({"re": 4.0, "im": 0.04}, "relative_permittivity").value     # (4+0.04j), exp(-i omega t)
convert_complex({"n": 3.48, "k": -0.002}, "refractive_index").error         # E-GAIN: k >= 0 is loss
```

## 값의 규칙

- **차원 있는 숫자는 단위를 함께 씁니다.** 데이터시트처럼 `"10 MPa"`, `"1550 nm"`,
  `"25 degC"`, `"12 ppm/K"`로 씁니다. 맨 숫자는 무차원 물리량과 개수에만 받으며,
  `youngs_modulus`에 `200000`을 쓰면 `E-UNIT-MISSING`입니다. 0도 예외가 아니어서 `"0 V"`로
  씁니다. 각도는 항상 `deg` 또는 `rad`를 붙입니다.
- **물리량마다 받는 단위 목록(메뉴)이 닫혀 있습니다.** 헷갈리는 단위는 넣지 않습니다.
  탄성 계수나 하중에는 `mPa`가 없고 도체에는 `mS/m`가 없습니다. 대소문자만 다른 두 표기를
  같은 메뉴에 두지 않으므로 `MPa` 자리에 쓴 `mPa` 같은 대소문자 실수는 읽히지 않고 항상
  이름을 밝혀 거부됩니다.
- **`degC`는 섭씨 눈금 위의 한 점입니다.** 절대 온도 값의 단위 전체로만 받습니다. 온도차,
  허용오차, 모든 복합 단위에는 `K`나 `mK`를 씁니다: `"1 mK"`, `"W/(m K)"`, `"ppm/K"`.
- **모든 값은 물리량의 정식 단위로 한 번, 정확하게 바뀝니다.** 정식 단위는 일관 SI이며
  `propagation_loss`(dB/m)와 `bend_loss`(dB/(90 deg))만 예외입니다.
- **`fix`는 값을 바꾸지 않고, `suggestion`은 바꿀 수 있습니다.** fix는 모든 SI 값을 그대로
  두므로 도구가 묻지 않고 적용해도 됩니다. suggestion은 뜻이 바뀌므로 바뀌기 전후의 SI 값을
  보여 주고 사람이 확인해야만 적용합니다.

## 물리량 문자열

```
quantity = number 1*SP unit            ; "25 degC", "1.2e-3 1/K"
         / number ("%" / "°C" / "°")   ; "40%", "25°C", "8°" are read as "40 %", "25 degC", "8 deg"
number   = ["+" / "-"] 1*DIGIT ["." 1*DIGIT] [("e" / "E") ["+" / "-"] 1*DIGIT]
unit     = one entry of the spelling table
```

- 숫자는 숫자로 시작해야 합니다(`.5`가 아니라 `0.5`). 소수점 쉼표와 천 단위 구분자는 없습니다.
- 숫자와 단위 사이에는 공백 하나가 필요합니다. `"2eV"`와 `"25K"`는 거부되고 fix로 `"2 eV"`,
  `"25 K"`를 줍니다. 잘못 읽힐 수 없는 위의 세 붙임 형태만 받습니다. `"25℃"`는 fix
  `"25 degC"`와 함께 거부하고, `"25 ℃"`는 받습니다.
- 여기서 받는 값의 형태: 물리량 문자열, 맨 숫자(JSON 숫자, `int`, `float`, `Decimal`,
  `Fraction`, numpy 스칼라), 단위 붙은 배열 `{"unit": "nm", "values": [...]}`(중첩 목록은
  모양을 유지. 어떤 시퀀스든, numpy 배열처럼 `tolist()`가 있는 배열도 됨), 무차원 배열
  `{"values": [...]}`, 물리량 문자열 3개 이하의 짧은 벡터(`["0 MPa", "-5 MPa"]`).
  `"unit": "1"`은 쓰지 않습니다. 무차원 값은 맨 숫자입니다.
- 숫자만 담은 문자열(`"0.3"`, `"2"`)은 맨 숫자가 아닙니다. 무차원 물리량이나 개수에서는 JSON
  숫자를 fix로 주는 `E-UNIT-UNKNOWN`(`0.3`, `2`)이고, 차원 있는 물리량에서는 `E-UNIT-MISSING`입니다.
- Python float는 가장 짧은 `repr`로 읽습니다. 따라서 `0.1`은 JSON 텍스트 `0.1`처럼 10진수
  0.1을 뜻합니다. numpy `float32`는 그 정확한 double(`0.30000001192092896`)로 읽습니다. numpy를
  가져오지는 않습니다.
- 개수(`mode_count`, `pml_order` 등)는 정수 리터럴입니다. `2.0`이 아니라 `2`입니다. `2.0`,
  `Decimal("2E+1")`, `Fraction(2)`는 정수를 fix로 주는 `E-DOMAIN`입니다.
- `Conversion.number_text`는 쓴 그대로의 숫자이고 `Conversion.unit_text`는 문자 대응표를 거친
  뒤 쓴 그대로의 단위입니다(`"28.5 °"`: `"28.5"`와 `"deg"`. `"148 W/m/K"`: `"W/m/K"`이고
  `text`는 `"148 W/(m K)"`). 도(degree)를 받는 메셔처럼 쓴 숫자가 필요한 쪽은 여기서 읽습니다.
  `math.degrees(q("30 deg", "minimum_angle"))`은 정확히 30이 아닙니다.
- `is_quantity_text(s)`는 숫자, 공백 하나, 두 표 가운데 하나에 있는 단위로 이루어진 문자열
  (`"0.5 um"`, `"10 mPa"`, `"40%"`)이면 True, 식(`"w/2"`, `"220 nm + gap"`)이나 맨 숫자면
  False입니다. 문서 리더가 단위 붙은 값과 식을 가릴 때 씁니다.

## 배열과 복소수 값

`convert_array(values, quantity, path=...)`는 위의 배열 형태를 받아 `ArrayConversion`을
돌려줍니다. 쓴 모양 그대로의 SI 값(실패한 항목은 `None`), 항목마다의 `Conversion`, 모든
진단을 담으며, 진단은 배열 자체의 것(모르는 키, 빠진 `values`, 거부된 단위)이 먼저이고 그다음
항목의 것이 차례로 옵니다. 잘못된 값에 예외를 일으키지 않습니다. 단위 붙은 배열 안의 문자열이나
bool, 문자열 4개 이상의 목록, 배열이 아닌 객체는 그 경로의 `E-VALUE-FORM`입니다. `q_array`는
예외를 일으키는 `convert_array`입니다. 형태가 틀리면 `TypeError`, 첫 오류는 `UnitError`,
경고는 각각 `UnitWarning`입니다.

`convert_complex(value, quantity, path=..., allow_gain=False)`는 복소 물리량을 하나뿐인 시간
규약 exp(−iωt)로 읽습니다.

| 형태 | 물리량 | 예 |
|---|---|---|
| `convert`가 받는 실수 값 | 모두 | `1.45`, `4`, `"50 Ohm"` |
| 맨 숫자의 `{"re": .., "im": ..}` | `refractive_index`가 아닌 무차원 복소 물리량(`relative_permittivity`, `relative_permeability`) | `{"re": 4.0, "im": 0.04}` |
| 맨 숫자의 `{"n": .., "k": ..}` | `refractive_index`만 | `{"n": 3.48, "k": 0.01}` |

실수부(`re`, `n`)는 물리량의 허용 범위와 타당 범위로 검사하고(`"n": 0`은 `E-DOMAIN`),
허수부는 맨 숫자로서 범위만 검사합니다. 수동 재료 물리량(`refractive_index`,
`relative_permittivity`, `relative_permeability`)에서 허수부나 `k`가 음수이면 그 부분 경로의
`E-GAIN`이며, "출처가 exp(+jωt)를 쓴다면 허수부의 부호를 바꾸라"는 안내와 부호를 바꾼 숫자를
suggestion으로 줍니다(fix는 아님). `allow_gain=True`면 받습니다. `[re, im]` 쌍,
`refractive_index`의 `{"re", "im"}`, 다른 물리량의 `{"n", "k"}`, 실수 물리량이나 차원 있는
물리량의 객체는 `E-VALUE-FORM`이고, 빠지거나 모르는 키는 `E-KEY-MISSING`이나
`E-KEY-UNKNOWN`입니다. 결과 `ComplexConversion`은 복소 SI 값, 정확한 실수부·허수부, 읽은 형태
(`"real"`, `"re_im"`, `"n_k"`), 진단을 담습니다.

## 정확한 변환

숫자는 10진 텍스트에서 `fractions.Fraction`으로 읽고, 단위의 정확한 유리수 계수를 곱하고
(`degC`면 오프셋 273.15를 더하고), 정식 단위의 계수로 나눈 뒤 double로 **한 번만** 반올림합니다.

- `"200 GPa"`, `"200000 MPa"`, `"2e11 Pa"`는 비트까지 같은 double이 됩니다.
  `"25 degC"`는 298.15에 가장 가까운 double입니다.
- 계수는 정확합니다(응력 확대 계수 단위 셋의 제곱근만 예외, 아래 참고): `in` = 0.0254 m, `mil` = 25.4 µm,
  `psi` = 44482216152605/6451600000 Pa, `atm` = 101325 Pa, `eV` = 1.602176634e-19 J.
  `deg`는 40자리로 한 번 반올림한 π로 만든 π/180이므로 `"180 deg"`는 `math.pi`입니다.
  `dB/(180 deg)`는 정확히 `dB/(90 deg)`의 절반입니다.
- **범위.** 바꾼 값이 유한하지 않거나, 0이 아니면서 크기가 1e-300보다 작으면(double로 비정규
  수나 0.0) `E-DOMAIN`입니다: `"1e400 Pa"`, `"1e-330 m"`. 10진 지수가 ±1000을 넘는 숫자(지수를
  텍스트에서 읽으므로 `"1e999999999999999999999 Pa"`도)와 1100비트를 넘는 정수나 분수는 계산하기
  전에 거부합니다.
- 메시지와 `format()`은 숫자를 자릿수에서 직접 만들므로 호출한 쪽의 `decimal` 컨텍스트(정밀도,
  트랩)는 영향을 주지 않습니다.

## 단위 문자열을 읽는 방법

실행 중에는 단위 문법이 없습니다. 변환기는 네 단계를 거칩니다.

1. **문자 대응표.** 정해진 별칭 대응표를 문자열 전체에 적용합니다. 유니코드 정규화(NFC, NFKC)는
   하지 않습니다. NFKC는 `m²`를 `m2`로 바꾸기 때문입니다.

   | 쓴 것 | 읽는 것 |
   |---|---|
   | `µ`(U+00B5), `μ`(U+03BC) | `u` |
   | `Ω`(U+03A9), `Ω`(U+2126) | `Ohm` |
   | `Å`(U+00C5), `Å`(U+212B) | `Angstrom` |
   | `K`(켈빈 기호 U+212A) | `K` |
   | `°C`, `℃`(U+2103) | `degC` |
   | 단독 `°` | `deg` |
   | `㎚ ㎛ ㎜ ㎝ ㎞ ㎟ ㎠ ㎡`(U+339A–U+33A1, 한글 입력기와 PDF 복사에서 생김) | `nm um mm cm km mm^2 cm^2 m^2` |
   | 위 첨자 `⁰`–`⁹`와 `⁻` | `^`와 ASCII: `m⁻³` → `m^-3` |
   | `−`(U+2212) | `-`(숫자와 지수 모두) |
   | `·`, `⋅` | 공백 |
   | 줄바꿈 없는 공백과 얇은 공백(U+00A0, U+2007, U+2009, U+200A, U+202F) | 공백. 연속 공백은 하나로 |

   따라서 `"220 ㎚"`, `"25 ℃"`, `"3 µΩ·cm"`, `"148 W/(m·K)"`는 쓴 그대로 받습니다.
2. **철자 조회.** 단위 텍스트 전체를 고정된 철자표에서 찾습니다. 철자표는 받는 모든 철자를
   정식 단위 하나에 대응시킵니다: `W/(m K)`, `W/(m*K)`, `W/m/K`, `W m^-1 K^-1`,
   `W/(K m)`는 모두 `W/(m K)`입니다. 받지 않는 철자는 알려진 거부 목록에서 찾습니다. 둘 다에
   없으면 `E-UNIT-UNKNOWN`이며, "혹시" 후보는 대소문자를 무시했을 때 같은 메뉴 철자
   (`Mpa` → `MPa`)이고 suggestion으로 줍니다. 메뉴 밖의 철자도 대소문자를 무시하면 같을 때는
   메시지가 모든 읽기를 값과 함께 밝힙니다: `"1 ms/m"`은 `MS/m`(1e6 S/m, 메뉴에 있음)과
   `mS/m`(0.001 S/m, `electrical_conductivity` 메뉴에 없음)에 해당합니다.
3. **차원, 종류, 메뉴.** 단위는 물리량의 차원을 가져야 하고(`E-UNIT-DIMENSION`), `degC` 규칙을
   지켜야 하며(`E-DEGC-NOT-ABSOLUTE`), 물리량의 메뉴에 있어야 합니다(`E-UNIT-NOT-ACCEPTED`,
   메뉴를 보여 줌). 차원 오류는 그 단위를 메뉴에 가진 물리량을 밝히고, 그 차원의 대표 물리량을
   "Did you mean"으로 묻습니다(`MS/m`면 `electrical_conductivity`, `mm`면 `length`). 분광 키끼리는
   서로를 먼저 밝힙니다(`vacuum_wavelength`에 `"1550 THz"`: "Did you mean frequency?"). 모델
   파라미터(`lower_corner_frequency`, `plasma_energy` 등)와 `air_wavelength`는 밝히지 않습니다.
   거부 철자는 같은 차원의 물리량만 밝힙니다(`"MW"`는 megawatt, "which has the dimension of
   heat_rate"). 각도도 따지므로 `dB`를 `bend_loss`의 단위라고 하지 않습니다.
4. **변환**은 위와 같고, 이어서 허용 범위(`E-DOMAIN`)와 타당 범위(`W-MAGNITUDE`)를 봅니다.

**철자표.** 빌드 시점 생성기가 작은 문법으로 씁니다. 인수는 공백 하나나 `*`로 나누고, 분모는
`/x`, `/(x y)`, `/x/y`로 쓰며, 음의 거듭제곱을 한 줄로 쓰고, 인수의 모든 순서를 씁니다.
붙여 쓴 형태(`W/mK`, `Nm`)와 괄호 없는 `a/b c` 형태(`W/m K`)는 절대 쓰지 않습니다. 도구가 쓰는
정식 형태는 ASCII이며 인수를 공백 하나로 나누고, `/`는 많아야 하나, 인수가 둘 이상인 분모는
괄호로 묶고, 지수는 `^n`으로 씁니다: `W/(m K)`, `J/(kg K)`, `kg/m^3`, `S/m`, `1/K`,
`Ohm m`, `dB/m`. 출력에만 쓰는 두 단위는 지수가 반정수이며 괄호 안에 씁니다: `1/m^(1/2)`,
`1/m^(3/2)`(`m^(-1/2)`, `m^(-3/2)`로도 읽음). 어느 입력 메뉴에도 없습니다.
응력 확대 계수의 네 입력 이름(`stress_intensity_factor`, `reference_stress_intensity_range`,
`threshold_stress_intensity_range`, `fracture_toughness`)도 반정수 지수를 받습니다: `MPa m^(1/2)`,
`N/mm^(3/2)`, `psi in^(1/2)`, `ksi in^(1/2)`. 뒤의 셋은 제곱근이 무리수라 π처럼 40자리까지
둡니다. 다른 물리량은 이런 단위를 가질 수 없습니다. 반정수 지수는 이 꼴로만 읽습니다.
`MPa sqrt(m)`, `MPa m^0.5`, `MPa√m`은 `^(1/2)`로 고쳐 쓴 수정안과 함께 거부합니다.

**알려진 거부 목록.** 같은 생성기가 알아보지만 거부하는 철자를 코드와 읽는 법과 함께 씁니다.

| 철자 | 코드 | 메시지 내용 예 |
|---|---|---|
| 닫힌 기호 목록에 없는 SI 접두 기호(`mPa`, `Mm`, `MW`, `MV`, `MOhm`, `dam`, `Tm` 등) | `E-UNIT-NOT-ACCEPTED` | "`mPa`는 millipascal". suggestion으로 `"10 MPa"`와 메뉴 단위로 쓴 같은 값 |
| 복합 단위 안의 `degC`(`W/(m degC)`, `ppm/degC`, `1/degC`, `degC/m`) | `E-DEGC-NOT-ABSOLUTE` | fix: 같은 숫자에 `K`(`"12 ppm/K"`) |
| 붙여 쓴 형태나 `a/b c` 형태 안의 `degC`(`J/kg°C`, `W/m°C`, `W/m degC`) | `E-UNIT-AMBIGUOUS` | `K`로 쓴 읽기(`J/(kg K)`)와 "write K". fix는 없음 |
| 메뉴 복합 단위의 대소문자 닮은꼴(`mW/(m K)` 자리의 `MW/(m K)`, `MOhm/mm`, `W/Mm^2`) | `E-UNIT-NOT-ACCEPTED` | "`MW/(m K)` is megawatt per metre kelvin" |
| 입력 메뉴의 복합 단위에서 인수 하나의 접두어만 흔한 다른 접두어(`p n u m k M G`, 미터에는 `c`도. 켈빈 인수는 제외)로 바꾼 것: `MW/m^3`, `mW/(m^2 K)`, `V/cm`, `mS/cm`, `1/mm`, `km^2` | `E-UNIT-NOT-ACCEPTED` | "`MW/m^3` is megawatt per cubic metre. As written it is 5e6 W/m^3". suggestion으로 메뉴 단위로 쓴 같은 값 |
| 외래 단위(`degF`, `Mpsi`, `R`, `Np`, `Np/m`, `Btu`, `kgf/mm^2`, `oz`, `ft`, `lb`, `lbf`, `Torr`, `mmHg`, `cal`, `micron`, `W/kg`; `d`, `mm/d`, `cm/d`, `m/d`: `day`로 씀 등) | `E-UNIT-NOT-ACCEPTED` | 정확한 환산(있으면 suggestion으로) |
| `^` 없는 거듭제곱(`m2`, `m3`, `um2`, `W/m2`) | `E-UNIT-NOT-ACCEPTED` | fix: `m^2` |
| 단위 `1` | `E-UNIT-NOT-ACCEPTED` | 무차원 값은 맨 숫자 |
| 붙여 쓴 형태와 `a/b c` 형태(`W/mK`, `J/kgK`, `Ohmm`, `Nm`, `kWh`, `W/m K`, `W/m^2 K`) | `E-UNIT-AMBIGUOUS` | 가능한 모든 읽기(`W/mK`: W/(m K) 또는 와트 매 밀리켈빈). fix는 없음 |

`bara`와 `psia`는 `absolute_pressure`에서 받고, `gauge_pressure`에서는
`E-ABSOLUTE-AS-LOAD`입니다. `barg`와 `psig`는 `absolute_pressure` 메뉴에 없고, 게이지·절대
표시가 붙은 값은 다른 단위로 바꿔 쓰자고 제안하지 않습니다. 절대 압력 = 게이지 압력 + 주변
압력이기 때문입니다. 두 목록 어디에도 없으면서 `degC`를 담은 단위 텍스트(`kW/(m degC)`)는
`E-UNIT-UNKNOWN`이며, 메시지가 복합 단위 안에는 `degC`를 쓰지 않는다고 알려 줍니다.

**닫힌 기호 목록.** 접두 기호는 하나씩 나열하며 생성하지 않습니다.

| 갈래 | 기호 |
|---|---|
| 길이 | `pm nm Angstrom um mm cm m km in mil` |
| 질량 | `mg g kg` |
| 시간 | `fs ps ns us ms s min h day` (`day` = 86400 s) |
| 온도 | `mK K degC`(오프셋 273.15, 절대 온도에만) |
| 전류 | `uA mA A kA` |
| 각도 | `urad mrad rad deg` |
| 주파수 | `Hz kHz MHz GHz THz` |
| 힘 | `mN N kN` |
| 압력, 응력 | `Pa kPa hPa MPa GPa bar mbar atm psi ksi`. 게이지 표시 `barg psig`, 절대 표시 `bara psia` |
| 에너지 | `meV eV mJ J kJ MJ` |
| 전력 | `pW nW uW mW W kW` |
| 전위 | `uV mV V kV` |
| 저항 | `nOhm uOhm mOhm Ohm kOhm` |
| 컨덕턴스 | `uS mS S kS MS` |
| 정전용량, 인덕턴스, 전하 | `fF pF nF uF F`; `pH nH uH mH H`; `pC nC uC mC C` |
| 물질량, 자기(예약) | `mol`; `mT T Wb` |
| 비, 로그 | `1 % ppm dB`(`dB`는 항상 전력비의 10·log₁₀) |

`MS`(메가지멘스)는 `electrical_conductivity` 메뉴(`MS/m`)에만, `mS`는 컨덕턴스 메뉴에만
있으므로 둘은 만나지 않습니다.

## 진단

진단은 `{code, severity, path, message, fix, suggestions, acknowledged}`이며
`<severity> <CODE> at <path>` 다음에 무엇이 잘못되었는지, 물리적으로 무슨 뜻인지, 그대로 쓸 수
있는 fix나 suggestion을 출력합니다(메시지는 영어).

```
error E-UNIT-NOT-ACCEPTED at physics.solid.conditions.bore.gauge_pressure
  "10 mPa": "mPa" is millipascal. As written it is 0.01 Pa. It is not accepted for gauge_pressure. Accepted: Pa kPa MPa GPa bar mbar psi ksi barg psig.
  Suggestion (not applied automatically): "10 MPa" (1e7 Pa; as written 0.01 Pa)
  Suggestion (not applied automatically): "0.01 Pa" (0.01 Pa)
```

값 하나에는 오류가 많아야 하나이며, 먼저 맞는 규칙이 이깁니다.

1. (나중의 문서 리더) 그 자리에서 거부되는 키
2. 모르는 키(여기서는 모르는 물리량 이름 `E-KEY-UNKNOWN`. 등록부의 기호와 거부 별칭으로 "혹시"를
   줌: `E` → `youngs_modulus`)
3. 차원 있는 자리의 맨 숫자: `E-UNIT-MISSING`
4. 문자 대응표 다음 조회. 두 목록 어디에도 없음: `E-UNIT-UNKNOWN`
5. 여러 뜻으로 읽히는 철자: `E-UNIT-AMBIGUOUS`
6. 다른 차원의 단위: `E-UNIT-DIMENSION`(`thermal_conductivity`에 `"58 MS/m"`: "a unit of
   electrical_conductivity")
7. 온도차나 복합 단위 안의 `degC`: `E-DEGC-NOT-ABSOLUTE`(복합 단위는 fix, 온도차는 suggestion만)
8. 그 밖의 알려진 거부 철자: 그 코드(읽는 법을 밝힌 `E-UNIT-NOT-ACCEPTED`, 게이지 자리의
   `bara`/`psia`는 `E-ABSOLUTE-AS-LOAD`)
9. 차원은 맞지만 메뉴에 없는 받는 철자: 메뉴를 보여 주는 `E-UNIT-NOT-ACCEPTED`
   (`vacuum_angular_wavenumber`에 `"6451.6 1/cm"`: "1/cm is a unit of vacuum_wavenumber")
10. 정확한 변환과 범위 검사: `E-DOMAIN`
11. 허용 범위: `E-DOMAIN`
12. 타당 범위: `W-MAGNITUDE`. 그럴듯한 접두 실수를 suggestion으로 줌(강철의 `"210000 Pa"`,
    1/K 숫자를 `ppm/K`로 쓴 `"1.2e-5 ppm/K"`)

90–110 kPa의 `gauge_pressure`는 `W-GAUGE-ATMOSPHERIC`도 냅니다. `q()`는 오류면 `UnitError`를
일으키고 경고는 각각 `UnitWarning`으로 냅니다. `convert()`는 둘 다 돌려줍니다. 등록부는 규칙의
진단 코드를 모두 영어·한국어 한 줄 제목과 함께 담습니다(`DIAGNOSTIC_CODES`). 설계의 58개,
문서 리더를 위한 8개(`E-FORMAT`, `E-JSON`, `E-VALUE-FORM`, `E-MATERIAL-UNKNOWN`, `E-CONTRACT`,
`W-SHAPE-DROPPED`, `W-PIECE-DROPPED`, `I-MESH-CONTROL-RAISED`), 다중 물리 루프의 `E-LOOP-DIVERGED`,
3D 경로의 `E-3D-COMBINATION`, `I-MESH-ESTIMATE`, `I-SURFACE-SAMPLED`, `E-MESH-COUNT`, `I-THIN-LAYER`,
`I-MESH-GRADING-CAPPED`, `I-MESH-CONDUCTOR-EDGES`, `thermal.transient3d`의 `I-STEP-SIZES`, `joule.steady3d`, `joule.transient3d`, `electric.steady3d`의 `I-NO-CURRENT`,
가리키는 경고에 닿지 않는 `accept`의 `I-ACCEPT-UNUSED`,
전기화학 문서의 `W-NEGATIVE-CONCENTRATION`, `W-STEP-HALVES-DISAGREE`, `W-STEP-ERROR-ESTIMATE`, `W-LAYER-UNRESOLVED`, `W-STOICHIOMETRY-SIGN`, `W-REACTION-NO-SPECIES`, `W-REACTION-CONCENTRATION-INDEPENDENT`, `W-ELECTRONS-MISMATCH`, `I-FIRST-STEP-RESTARTED`, 수분 문서의 `W-EXPOSURE-MESH`, 유효 물성 문서의 `W-CELL-MESH`, 골조 문서의 `I-NODE-ON-MEMBER`,
`W-NODE-ON-MEMBER`, `W-FRAME-SUBDIVISION`,
`mechanics.finite_strain_plasticity3d`의 `E-PATH-STOPPED`, `W-PLASTIC-BIFURCATION`, `W-MEAN-DILATATION-SOFT`, 이 형식과 3D 구조 문서의 `W-P1-LOCKING`, `mechanics.thermoelastic3d`와 `mechanics.buckling3d`의 `W-P2-THIN-PLATE`, 육면체 격자의 `W-MESH-ASPECT`와 `W-CELL-MEAN-STRESS`,
볼트로 조인 고체의 `W-JOINT-OPENS`, `W-JOINT-SLIPS`, `W-BOLT-PUSHES`, `I-JOINT-UNCHECKED`,
`mechanics.response_spectrum3d`와 `mechanics.random_vibration3d`의 `W-MODES-INCOMPLETE`, 앞 유형의 `W-CLOSE-MODES`와 `W-RIGID-MODES`,
`results.fatigue`의 `W-FATIGUE-UNBOUNDED`와 `W-FATIGUE-SIGN`, `mechanics.prestressed_modes3d`와 `mechanics.rotating_modes3d`의 `W-PRESTRESS-SUPPORT-RELEASED`와
`W-PRESTRESS-UNSTABLE`(앞의 것은 `mechanics.shell_buckling3d`도), `mechanics.shell_buckling3d`의 `W-LOAD-ON-SUPPORT`, `mechanics.rotating_modes3d`의 `W-LARGE-STATIC-DEFORMATION`, `simcase validate`의 `W-MESHER-MISSING`, 준정전 종류의 `W-CHARGE-REVERSAL`·`W-METAL-START`·`W-CHARGE-TIME-STEP`·`W-FIELD-RESOLUTION`(`em.electrostatics2d`, `em.magnetostatics2d`, `em.electrostatics3d`에도 있으며, 3D에는 `W-CHARGE-NOT-JUDGED`도 있음)·`W-QUASISTATIC`·`W-WAVEFORM-SAMPLING`(과도 유동 문서도)·`W-POTENTIAL-JUMP`,
`mechanics.state_space3d`의 `W-FREQUENCY-ROUNDING`, `W-MODEL-ERROR`, `W-NO-EFFECT`(이 유형은 `W-P1-LOCKING`도 냄), 유동 문서의 `W-LAMINAR-LIMIT`, `W-PRESCRIBED-FLOW`, `W-PRESSURE-UNCERTAIN`, `I-CORNER-MAXIMA`, `mechanics.elasticity2d` 모서리 균열의 `W-CRACK-GRID`와 `W-CRACK-FACES-OVERLAP`(뒤의 것은 `mechanics.crack3d`도), `mechanics.crack3d`의 `W-CRACK-END`와 `W-CRACK-TUBES`, 그 `results.crack_growth`의 `W-CRACK-GROWTH-SCALE`과 `W-CRACK-LENGTHS`,
직교이방성 3D 고체의 `I-DEFAULT-AXES`, 수분 문서의 `W-STEP-UNBOUNDED`,
위상 최적화 문서의 `W-FILTER-RADIUS`와 `W-ITERATION-LIMIT`,
`em.electrostatic_actuation2d`의 `W-ACTUATION-EARLY-INSTABILITY`·`W-ACTUATION-CORNERS`·`W-ACTUATION-MESH-MODES`·`W-ACTUATION-ABOVE-LIMIT`·`W-ACTUATION-NEAR-LIMIT`, 추적 문서의 `W-TRACE-LIMITED`,
`em.transient_eddy2d`와 `em.transient_eddy3d`의 `W-CURRENT-STEP`, 와전류 문서의 `W-SKIN-DEPTH`, `thermal.phase_change2d`의 `W-PHASE-STEP`, `thermal.phase_change3d`의 `E-SOLVE`, `W-PHASE-INEXACT`, `W-PHASE-BOUNDS`, `I-PHASE-CONDUCTION-ONLY`, `I-PHASE-HEAT-STEP`, `I-PHASE-NOT-REACHED`, `thermal.phase_change2d`와 `thermal.phase_change3d`의 `I-TIME-STEP-NO-VERDICT`와 `I-TIME-STEP-CHECK-OFF`, `thermal.transient2d`와 `thermal.transient3d`의 `W-TRANSIENT-OVERSHOOT`와 `W-TIME-STEP`(뒤의 것은 `joule.transient3d`, `thermoelectric.transient3d`, `results.fatigue`, 상변화 종류와 `em.transient_eddy3d`, 과도 유동 문서, `species.transport2d`도), `thermal.steady2d`, `thermal.steady3d`와 정상 Joule 문서의 `W-SOURCE-RESOLUTION`과 `W-CONDUCTIVITY-RESOLUTION`, 전기전도·Joule·열전·전기 준정적·액체 금속 관로·전기화학 문서의 `W-CONTACT-WITHOUT-AREA`, 정상 Joule 문서와 `thermoelectric.steady3d`의 `W-THERMAL-RUNAWAY`, `em.magnetostatics2d`, `em.magnetostatics3d`, `em.transient_eddy3d`, `em.moving_conductor3d`의 `W-SATURATION`, `species.transport2d`의 `W-CONCENTRATION-LAYER`·`W-CONCENTRATION-RANGE`·
`W-INFLOW-NO-INLET`, `mechanics.vibroacoustic_exterior3d`의 `W-SOLID-WAVELENGTH-MESH`·`W-FLUID-WAVELENGTH-MESH`·`W-NARROW-GAP-MESH`·`W-WET-SURFACE-MESH`·`W-RESPONSE-MESH`·`W-SLOW-COUPLING`·`W-POINT-NEAR-SURFACE`·`W-EXTERIOR-ACOUSTICS`, `em.modes2d`의 `W-MODE-WINDOW`, `em.modes2d`·`em.driven3d`·`em.cavity3d`·`em.tm0_axisymmetric`과 3D 음향 문서의 `W-WAVELENGTH-MESH`, `em.driven3d`의 `W-EDGE-ORDER`와 `W-LAYER-RETURN`, `em.moving_conductor3d`의 `W-MOVING-AXIAL-FIELD`, `em.rotating_machine2d`·`em.rotating_machine_static2d`의 `W-TORQUE-MESH`, `em.driven3d`·`em.tm0_axisymmetric`의 `W-PORT-NEAR`, `acoustics.thermoviscous2d`의 `W-BOUNDARY-LAYER-MESH`·`W-BOUNDARY-LAYER-RANGE`·`W-TRANSMISSION-END`,
`acoustics.pressure3d`·`acoustics.thermoviscous2d`의 `W-POROUS-RANGE`·`W-POROUS-MESH`·`W-POROUS-FRAME`·`W-ABSORPTION-PLANE-WAVE`·`W-BAND-RESOLUTION`,
`acoustics.thermoviscous2d`·`acoustics.pressure3d`의 `W-PERFORATED-PLATE-RANGE`·`W-PERFORATED-PLATE-LEVEL`,
`acoustics.pressure3d`의 `W-PERFORATED-PLATE-RIM`,
`mechanics.phase_field_fracture2d`의 `W-RESOLUTION`·`W-LENGTH-SCALE`·`W-LOAD-STEP`·`W-CRACK-CLOSING`·`W-BAND-LOCKING`·`I-CRACK-RUN`, `mechanics.plate2d`와 평면 위 `mechanics.shell3d`의 `W-PLATE-MESH`, `em.electrostatic_actuation2d`의 `W-ACTUATION-MESH`, 굽은 셸 문서의 `W-SHELL-MESH`와 `W-SHELL-THICK`, 정적 판과 셸의 `W-POINT-STRESS`와 `W-EDGE-STRESS`(뒤엣것은 `mechanics.laminate_damage2d`에도), `layers`가 있는 판과 셸 문서의 `W-LAYER-SHEAR`와 `W-FACE-WRINKLING`, `mechanics.phase_field_fracture3d`의 저장·비용 코드 `I-`·`W-`·`E-PHASE-FIELD-STORAGE`와 `I-`·`W-PHASE-FIELD-COST`, 엔진 경고
코드 `W-STRENGTH`·`W-POISSON`·`W-PHASE-FIELD-ENGINE`(이 유형은 `W-RESOLUTION`·`W-LENGTH-SCALE`·`W-LOAD-STEP`·`W-CRACK-CLOSING`·`W-BAND-LOCKING`도 냄), `results.mesh_check`를 받는 문서의 `W-MESH-CHANGE`와 `W-PEAK-UNBOUNDED`, 결과를 판단하려고 다시 풀어 보는 문서의 `W-CHECK-FAILED`, `fsi.steady2d`의 `W-FSI-SOLID-CELLS`와 `W-FSI-FLUID-CELLS`, `fsi.steady2d`·`fsi.transient2d`의 `W-FSI-INTERFACE-POWER`, `fsi.transient2d`의 `W-FSI-ENERGY`·`W-FSI-TIME-STEP`·`W-FSI-TIME-STEP-UNCHECKED`·`I-FSI-TIME-STEP-NOT-CHECKED`·`I-FSI-TIME-STEP-RINGING`와
`W-WEAK-SHOCK-LIMITER`까지), `flow.mhd_duct2d`·`flow.mhd2d`의 `W-MHD-HARTMANN-LAYER`·`W-MHD-SIDE-LAYER`·`W-MHD-TURBULENT`·`W-MHD-WALL`·`W-MHD-ENGINE`·`I-MHD-FIELD-IDLE`·`I-MHD-FIELD-ALONG-FLOW`, `flow.mhd3d`의 `W-MHD-END-FIELD`·`W-MHD-SHORT-DUCT`·`W-MHD-FACTORIZATION`·`W-MHD-MEMORY`, `thermal.mhd_duct2d`의 `E-MHD-CRITICAL-HEATING`·`W-MHD-NEAR-CRITICAL`·`W-MHD-OWN-HEAT`·`W-MHD-NOT-DEVELOPED`·`W-MHD-AXIAL-CONDUCTION`·`W-MHD-ENTRY-MESH`, 축대칭 자기장 종류의 `W-AXISYMMETRIC-FLUX`, `mechanics.elastohydrodynamic_contact`의 `W-EHL-FILM-GRID`~`W-EHL-FRICTION`·`W-OIL-EXTRAPOLATED`·`I-EHL-SPIKE`, `thermal.transient_conjugate2d`의 `W-HEAT-CAPACITY-RANGE`·`W-TEMPERATURE-EXCURSION`·`W-LOAD-RESOLUTION`·`W-ADVECTED-REGIONS`·`I-INITIAL-JUMP`·`I-INLET-UNSETTLED` 등이고, 그 밖에
문서 종류와 함께 더한 것들입니다. 이 모듈은 그중 16개를 냅니다(`E-VALUE-FORM`과 `E-GAIN`은 `convert_array`와
`convert_complex`에서). 영역 문서의 `I-CIRCLE-SIDES`(가장 적은 변으로 메시한 원)와 `simcase validate`의
`I-CHECKED-AT-RUN`(메시가 있어야 하는 `thermal.phase_change2d` 확인으로, 문서를 실행할 때 함),
`thermal.steady3d`의 `W-ENCLOSURE-BALANCE`, 와전류 문서의 `W-SKIN-DEPTH`와 `W-CONDUCTOR-LOSS-MESH`, `em.driven3d`와 `acoustics.pressure3d`의 `W-ABSORBING-GUIDE`, 선형 역학 형식의 `W-SMALL-STRAIN`, 열탄성 3D 형식과 가열한 적층의 `W-THERMAL-BUCKLING`, `mechanics.plasticity3d`의 `W-LOAD-STEPS`, `mechanics.hyperelasticity3d`의 `W-UNSTABLE-EQUILIBRIUM`, `mechanics.transient3d`의 `W-FEW-TIME-STEPS`, `mechanics.harmonic3d`의 `W-RESONANCE-SKIPPED`와 `I-RESONANCE-SKIPPED`, 두 형식의 `W-ROUNDING-UNCERTAIN`(반올림을 보정하고 남은 것), 3D 흐름 문서의 `W-CELLS-ACROSS`(메시가 막거나 거의 풀지 못하는 통로), 다중물리 sweep의 `I-MODES-NOT-MATCHED`도 등록부에
있습니다.

`I-FSI-THIN-SOLID`, `fsi.steady2d`의 `I-FSI-BALANCED-LOAD`, 고체 열 해석 문서의 `I-VERY-HOT`, `flow.richards2d`의 `W-RICHARDS-PONDING`·`W-RICHARDS-HEAD-NOT-LEVEL`·`I-RICHARDS-SUBSTEPS`, `flow.compressible2d`의 오용·저마하·끝 시각·약한 충격파 코드 11개(`E-INFLOW-DIRECTION`부터
`mechanics.frame_large_displacement3d`도 `E-PATH-STOPPED`(멈춘 하중 경로, 수렴한 부분은 오류와 함께 남음)를 내며,
`W-LOAD-ABOVE-LIMIT`(전체 하중 아래의 극한점), `W-PATH-JUMP`(다른 가지로 건너뛰었을 수 있는 하중 제어 단계),
`W-YIELD-EXCEEDED`(재료의 항복 응력을 넘은 탄성 섬유 응력), `W-COARSE-COMPRESSED-MEMBER`(골조 엔진이 좌굴·극한 하중을
1 % 안에서 얻는 데 필요한 수보다 요소가 적은 압축 보), `W-CRITICAL-POINT-PASSED`(하중 제어에서 바뀐 임계점 지표),
`W-CRITICAL-POINT-UNPLACED`(엔진이 위치를 정하지 못한 임계점과 그 구간), `W-FRAME-ENGINE`(골조 엔진의 그 밖의 경고,
내용 그대로), `W-BIFURCATION-BELOW-LOAD`(전체 하중 아래의 분기점), `W-PATH-END-UNSTABLE`(불안정한 상태, 또는 안정성이
정해지지 않은 상태에서 끝나는 호장법 경로), `W-PATH-BRANCH-UNSURE`(최소 호장에서 가지 연속성 검사를 통과하지 못한
호장법 단계), `W-PATH-DOUBLED-BACK`(떠났던 경로의 앞 상태로 돌아온 호장법 상태), `W-LIMIT-POINT-CONTRADICTED`(자기 상태가 자리 잡은 극한점과 어긋나는 호장법 경로), 정보 `I-LIMIT-POINT-UNPLACED`(같은 종류의 극한점 둘이 연달아 자리 잡고 그 사이의 극값은 자리 잡지 않음)를 더합니다: 코드 150개. 그 기록에는 `negative_eigenvalue_count`(단위 `1`, 결과, 정해지지 않은 곳은 −1)가
더해집니다.

**fix**는 닫힌 목록에서만 나옵니다: 복합 단위 안의 `degC`를 `K`로, 빠진 공백
(`"2eV"` → `"2 eV"`, `"25℃"` → `"25 degC"`), `^` 없는 거듭제곱(`m2` → `m^2`), 무차원 물리량이나
개수에 쓴 숫자만 담은 문자열(`"0.3"` → `0.3`), 정수로 쓰지 않은 정수 개수(`2.0` → `2`). 붙임 형태, 문자 별칭, 정식이 아닌
철자는 쓴 그대로 받으며 `Conversion.text`가 정규화한 텍스트를 담습니다(`"148 W/m/K"`면
`"148 W/(m K)"`). 나머지는 모두 **suggestion**입니다: 대소문자·접두 후보(`"10 mPa"`에
`"10 MPa"`), 더 읽기 쉬운 메뉴 단위로 쓴 같은 값(`"2 MW"`에 `"2000 kW"`), `degC` 온도차의 같은
숫자를 `K`로, 타당 범위를 벗어난 그럴듯한 실수. 다른 단위로 바꿔 쓴 값은 정확히 같은 double로
되돌아오는 가장 짧은 숫자로 씁니다.

## 등록부

JSON 파일 두 개가 모듈 옆에 패키지 데이터로 들어갑니다.

- `physmat/quantities.json`: 검토하는 원본. 물리량마다 차원, 정식 단위, 닫힌 메뉴(`"1"`은
  맨 숫자), 종류(`ordinary`, `absolute`, `difference`, `fraction`, `count`), 계수(rank), 허용
  범위, 타당 범위, 쓰이는 곳, 허용 이름 수식어, "혹시"에 쓰는 기호와 거부 별칭, 차원 오류의
  힌트 표시(`hint`: 그 차원의 대표 물리량이면 true, 밝히지 않을 물리량이면 false. `family`:
  `spectral`), 영어·한국어 설명을 줍니다. 해당하는 곳에는 이름마다의 부호 문장 `sign`
  (`inward_heat_flux`: "positive enters the body"), `statistic_definitions`(`maximum_stress`),
  복소 응력에서 실수인 `maximum_stress`처럼 한정된 이름의 복소 여부를 지정하는 `name_complex`,
  기반 항목과 다른 이름의 계수 `name_rank`(`inward_heat_flux`는 스칼라인 법선 성분), 모델
  파라미터가 속한 모델 `scope`도 줍니다. 정확한 계수를 가진 닫힌 기호 목록(`barg psig bara psia`의
  `gauge`/`absolute` 표시 포함), 접두어, 외래 단위, 문자 대응표, 진단 코드, 출력 전용 수식어
  낱말, 표시 묶음도 담습니다.
- `physmat/unit_tables.json`: 원본에서 생성합니다. 차원·정확한 계수·각도 지수·이름을 가진
  정식 단위, 받는 모든 철자, 알려진 거부 목록, 쓸 수 있는 모든 물리량 이름, 기반 항목과 다른
  이름의 쓰이는 곳과 계수, 표시 묶음마다의 구성원.

```bash
python -m physmat.units --check                    # exit 1 if unit_tables.json is stale
python -m physmat.units --write                    # regenerate it (deterministic, sorted)
python -m physmat.units youngs_modulus             # describe a quantity
python -m physmat._unit_tables --write             # regenerate without reading unit_tables.json
```

생성기는 패키지 안에 들어 있어 R3 검사가 설치한 휠에서도 돕니다. `unit_tables.json`을 읽을 수
없으면(예: 병합 충돌 뒤) `physmat.units`를 가져올 수 없습니다. `python -m physmat._unit_tables
--write`는 `quantities.json`만 읽으므로 이 파일을 복구합니다.

**이름.** 물리량 이름은 기호나 단위가 아닌 ISO식 전체 이름이며 `lower_snake_case`입니다:
`thermal_conductivity`, `electrical_conductivity`, `youngs_modulus`,
`linear_expansion_coefficient`, `thermo_optic_coefficient`. 생성된 이름은 등록부가 허용하는
곳에서 앞에 방향·역할·통계 낱말 하나까지, 뒤에 성분 낱말 하나를 붙입니다:
`ambient_temperature`, `stress_free_temperature`, `maximum_temperature`, `inward_heat_flux`,
`outward_heat_rate_per_depth`, `stress_xy`, `displacement_x`, `minimum_overlap`,
`prescribed_temperature`, `outward_reaction_heat_rate_per_depth`. `_per_depth` 물리량은 따로
등록한 항목입니다. 출력 전용 역할 낱말(`evaluation`, `unnormalized`, `mass_normalized`)이 붙은
이름은 출력이어서 쓰이는 곳이 `api`와 `result`뿐이므로, `evaluation_temperature`는 문서에서 읽지
않습니다. 단위를 바꾸는 역할 낱말은 `reference_conductivity`처럼 따로 기반 항목을 만듭니다
(`unnormalized_electric_field`는 단위가 없고, `mass_normalized_electric_field`는 1/m^(3/2)).
등록부에는 항목 288개와 이름 421개가 있습니다(`physmat.units.names()`). galerkin 단계는
`galerkin`과 `galerkin-refsol`의 열·전기·역학 API를 위해 `reference_electric_potential`과 `initial_time`(역할
낱말), `design_velocity`(형상 운동의 설계 매개변수 한 단위당 m), `angular_frequency`(rad/s), `decay_rate`(1/s),
`curvature`(1/m), `thickness`, `displacement_gradient`, 출력 `strain_energy_density`(J/m^3)를 더했습니다.
전자기 API를 위해서는 공동 입력 `box_size`, `lower_corner_position`, `upper_corner_position`(m, 벡터)과
`frequency_limit`(Hz, 공진 열거의 상한. `maximum_`은 결과 통계에만 씁니다), 정전 출력
`electric_flux_density`(C/m^2)와 `applied_charge_per_depth`, `reaction_charge_per_depth`,
`residual_charge_per_depth`, `free_charge_per_depth`(C/m)를 더했고, `effective_index`,
`unnormalized_electric_field`(`unnormalized_electric_field_z` 포함), `unnormalized_electric_field_line_integral`에
공개 모드 함수를 위한 `api` 자리를 더했습니다.
또 `galerkin-refsol`의 계단형 굴절률 광섬유 참조해의 코어 반지름과 산란 원기둥의 반지름을 위해 `radius`(m)를
더했고, `galerkin-refsol` 재료 공진기 참조해의 닫힌 형식 해를 위해 `resonant_frequency`와 `wavenumber_squared`에
`api` 자리를 더했습니다. 축대칭 정전기는 `_per_depth` 전하에 대응하는 전체 회전의 총량
`applied_charge`, `reaction_charge`, `residual_charge`, `free_charge`(C, 출력 전용)를 더했습니다.
회전기 문서 kind는 결과 `torque`(N m, 메뉴 `N mm N m`;
회전자에 그 축에 대해 걸리는 토크, 반시계 방향이 양수)와 `induced_voltage`(V, 메뉴 `mV V`;
권선 쇄교 자속의 d lambda/dt)를 더했고, `geometry.machine`과
회전자 속도를 위해 `angular_velocity`(메뉴 `deg/s rpm rad/s`), `rotor_angle`, `arc_angle`,
`radius`에 문서 자리를 주었습니다. `rpm`은 회전에만 쓰는 단위입니다.
`3000 rpm`은 314.159 rad/s이고, 진동수는 `rpm`을, 각속도는 `Hz`를 거부합니다.
전기화학 문서 kind는 엔진 입력(농도, `diffusion_coefficient`, `species_flux`,
`exchange_current_density`, 전달 계수, `charge_number`, `equilibrium_potential`, `electrode_potential`,
`porosity`, `effective_transport_factor`, `specific_interfacial_area`, `electrical_conductivity`)에 문서
자리를 주었고, `concentration`(`mmol/cm^3`, 곧 mol/L. 기호 `mmol`을 더했고 리터는 없음),
`diffusion_coefficient`(`cm^2/s`), `species_flux`(`mol/(cm^2 s)`), `electrode_potential`(`mV`),
`specific_interfacial_area`(`1/cm`)에 둘째 단위를, `concentration`에 `minimum_`과 `maximum_` 통계를
주었습니다. 또 `stoichiometric_number`, `reaction_order`, `electron_number`(문서)와 결과 `overpotential`(V,
메뉴 `mV V`, `maximum_`), `relative_charge_balance`, `relative_species_balance`, 진단
`W-NEGATIVE-CONCENTRATION`을 더했습니다.
2D 접촉 문서 kind는 결과 `contact_force_per_depth`(N/m, 벡터; 몸체가 접촉면을 통해 받는 힘),
`tangential_traction`(Pa; 면 접선 방향의 마찰 견인력), `slip`과 `slip_increment`(m; 다른 면에 대한
접선 방향 상대 이동, 누적과 한 단계 안)를 더했습니다.

`em.transient_eddy3d`의 포화 철심은 `backward_euler_step_count`(문서, 1부터의 개수), `magnetic_flux_density`의
`maximum_` 통계(결과 `maximum_magnetic_flux_density`), 결과 `source_work`(J)와 `relative_energy_balance`, 진단
`W-CURRENT-STEP`을 더했습니다.

`flow.richards2d` 문서의 수문 단위: 닫힌 기호 목록에 `day`(정확히 86400 s, 접두어를 붙이지 않음)가 더해졌고,
`time` 메뉴에만 올라갑니다(`fs ps ns us ms s min h day`: 해석 시간과 표 시간; `time_step`, `duration`,
`output_times`는 설계 메뉴를 그대로 둡니다). `pressure_head`(`prescribed_`, `initial_`, `maximum_` 포함)와
`head_tolerance`는 `cm m`를, `volumetric_flux`(`inward_` 포함)와 `saturated_hydraulic_conductivity`는
`mm/day cm/day m/day m/s`를, `rainfall_rate`는 `mm/h mm/day cm/day m/day m/s`를 받습니다. 일(day)의 SI 기호
`d`는 "day로 쓰라"는 안내와 함께 이름으로 거부되고(단위마다 받아들이는 표기는 하나이며, `d`는 데시 접두어이기도
합니다), `mm/d`, `cm/d`, `m/d`도 그렇습니다. `d`는 형상 매개변수의 이름으로 계속 쓸 수 있고, `day`는 이제 단위 기호라서
쓸 수 없습니다. `km/day` 같은 다른 접두어 복합 단위는 그 읽기로 거부됩니다. 따라서
`"-50 cm"`는 정확히 -1/2 m이고 `"240 mm/day"`는 정확히 1/360000 m/s로, `"10 mm/h"`와 같은 double입니다.

메뉴 일부:

| 물리량 | 정식 단위 | 메뉴 |
|---|---|---|
| `length`, `depth`, `element_size` 등 | m | `pm nm Angstrom um mm cm m km in mil` |
| `temperature`(+ `ambient_`, `reference_`, `initial_`, `stress_free_`, `prescribed_`, 출력 `evaluation_`) | K | `K mK degC` |
| `temperature_difference`, `temperature_tolerance` | K | `K mK` |
| `thermal_conductivity` | W/(m K) | `W/(m K) mW/(m K) W/(cm K)` |
| `electrical_conductivity` | S/m | `S/m kS/m MS/m S/cm` |
| `youngs_modulus` | Pa | `Pa kPa MPa GPa psi ksi` |
| `gauge_pressure` | Pa | `Pa kPa MPa GPa bar mbar psi ksi barg psig` |
| `absolute_pressure` | Pa | `Pa kPa hPa bar mbar atm bara psia` |
| `linear_expansion_coefficient` | 1/K | `1/K ppm/K um/(m K)` |
| `vacuum_wavelength` | m | `nm um m` |
| `vacuum_wavenumber`(1/λ₀) | 1/m | `1/cm 1/m` |
| `vacuum_angular_wavenumber`(2π/λ₀) | rad/m | `rad/m rad/um` |
| `angular_frequency` | rad/s | `rad/s` |
| `decay_rate` | 1/s | `1/s` |
| `acoustic_pressure` (+ `prescribed_`; complex, exp(-i omega t)) | Pa | `Pa kPa` |
| `speed_of_sound` | m/s | `m/s` |
| `outward_normal_velocity` (complex) | m/s | `mm/s m/s` |
| `specific_acoustic_impedance` (complex) | Pa s/m | `Pa s/m` |
| `pml_absorption_rate`(s = 1 + iσ/ω의 σ_max) | 1/s | `1/s` |
| `creep_coefficient` (Garofalo A) | 1/s | `1/s` |
| `creep_stress_scale` (Garofalo α) | 1/Pa | `1/Pa 1/MPa` |
| `creep_stress_exponent` (Garofalo n) | 1 | `1` |
| `activation_energy` (Arrhenius Q) | J/mol | `J/mol kJ/mol` |
| `fatigue_strength_coefficient`, `fatigue_strength_exponent`([피로 손상](../galerkin/fatigue.md)의 Basquin σ_f′ > 0, b < 0) | Pa, 1 | `Pa kPa MPa GPa psi ksi`, `1` |
| `fatigue_ductility_coefficient`, `fatigue_ductility_exponent`(Coffin–Manson ε_f′ > 0, c < 0) | 1 | `1` |
| `ultimate_tensile_strength`(Goodman·Gerber 보정의 S_u > 0) | Pa | `Pa kPa MPa GPa psi ksi` |
| `particle_charge` (부호 포함), `particle_mass`, `particle_diameter`, `particle_density` ([입자 추적](../galerkin/particle_tracing.md)의 입자. 뒤의 셋은 > 0) | C, kg, m, kg/m^3 | `C`, `kg`, `pm nm Angstrom um mm cm m km in mil`, `kg/m^3 g/cm^3` |
| `ray_direction` (길이는 자유인 벡터), `step_length`, `path_length` (+ `maximum_`), `optical_path_length` ([광선 추적](../galerkin/ray_tracing.md). 마지막은 출력) | 1, m | `1`, `pm nm Angstrom um mm cm m km in mil`, `m` |
| `stress_intensity_factor`, `reference_stress_intensity_range`, `threshold_stress_intensity_range`, `fracture_toughness`([균열 진전](../galerkin/crack_growth.md), 0보다 큼) | N/m^(3/2) | `N/m^(3/2) MPa m^(1/2) N/mm^(3/2) psi in^(1/2) ksi in^(1/2)` |
| `crack_length`, `reference_growth_rate`(한 주기의 진전, 0보다 큼) | m | `pm nm Angstrom um mm cm m km in mil` |
| `front_averaging_length`([3D 균열 앞면](../galerkin/fracture3d.md)의 창 반폭; ≥ 0) | m | `pm nm Angstrom um mm cm m km in mil` |
| `paris_exponent`(0보다 큼), `walker_exponent`((0, 1]), `load_repeats`(0 이상), `load_factor`(하중의 배수), `surface_growth_ratio`([표면 균열](../simcase/crack_life.md#표면-균열), 0보다 큼) | 1 | `1` |
| `turn_count`(다발 코일의 감은 수, 0보다 큰 개수) | 1 | 맨 정수 |
| `outside_distance_limit`([필드 전달](../galerkin/coupling.md#사면체-메시-사이-전달)에서 점이 자기 바디의 원본 메시 밖에 놓일 수 있는 거리, 0 이상) | m | `pm nm Angstrom um mm cm m km in mil` |
| `volumetric_latent_heat`([상변화](../galerkin/phase_change.md)의 단위 부피당 융해 잠열 ρL, 0 이상) | J/m^3 | `J/m^3 MJ/m^3` |
| `solidus_temperature`, `liquidus_temperature`([상변화](../galerkin/phase_change.md) 물질이 모두 고체 또는 모두 액체인 온도) | K | `K mK degC` |
| `base_acceleration_spectral_density`([랜덤 진동](../galerkin/random_vibration3d.md)의 단측 기저 가속도 PSD, (m/s²)²/Hz, 0보다 큼) | m^2/s^3 | `m^2/s^3` |
| `modal_damping_ratio`(구조 모드별 임계 감쇠 대비 비율, 0보다 큼) | 1 | `1` |
| `propagation_direction`(입사 평면파가 나아가는 방향; 정규화됨) | 1 | `1` |
| `excitation_direction`(균일 기저 가진 방향, 정규화됨) | 1 | `1` |
| `period`, `frequency`([설계 응답 스펙트럼](../galerkin/response_spectrum3d.md)의 꺾임점, 0보다 큼) | s, Hz | `s ms` |
| `spectral_acceleration`(의사 가속도 Sa = ω² Sd, 0보다 큼), `zero_period_acceleration`(누락 질량 보정의 a₀, 0 이상) | m/s^2 | `mm/s^2 m/s^2` |
| `rigid_response_coefficient`(응답 스펙트럼에서 모드 최댓값 가운데 바닥과 함께 움직이는 몫, 0–1) | 1 | `1` |
| `spectral_displacement`(Sd, 0보다 큼) | m | `um mm m in` |
| `propagation_loss` | dB/m | `dB/m dB/cm dB/mm` |
| `relative_humidity` | 1 | 맨 숫자, `%` |
| `shear_rate`(유동의 γ = sqrt(2 ε:ε); [비뉴턴 유동](../galerkin/non_newtonian.md) 멱법칙의 `reference_` 역할 포함) | 1/s | `1/s` |
| `equivalent_stress`(μγ, 일반화 뉴턴 유체 점성 응력의 크기; 출력) | Pa | `Pa kPa MPa` |
| `zero_shear_viscosity`, `infinite_shear_viscosity`, `plastic_viscosity`(Carreau, Carreau–Yasuda, Cross의 μ₀와 μ∞ ≥ 0; Bingham의 μ_p)와 `dynamic_viscosity`의 `reference_`, `minimum_`, `maximum_` 역할 | Pa s | `Pa s` |
| `flow_behavior_index`, `transition_exponent`, `rate_exponent`(점성 법칙의 n, a, m; > 0) | 1 | `1` |
| `time_constant`, `regularization_time`(Carreau와 Cross의 λ; Papanastasiou m_r; > 0) | s | `us ms s` |
| `activation_temperature`(Arrhenius 이동의 E/R; ≥ 0) | K | `K` |

Garofalo 크리프 상수(`creep_coefficient`, `creep_stress_scale`, `creep_stress_exponent`,
`activation_energy`)는 등록한 재료 데이터입니다. 아직 이를 쓰는 공개 솔버는 없고, 이를 쓰는 크리프
엔진은 `galerkin`의 비공개 모듈입니다.

다른 메뉴는 `physmat.units.menu(name)`으로 봅니다. 데이터에 관한 메모:

- 모든 메뉴는 정식 단위를 담습니다(검사함). 시작 표가 접두 단위만 적은 곳에는 정식 단위를
  더했습니다: `capacitance_per_length`에 `F/m`, `inductance_per_length`에 `H/m`,
  `huray_sphere_radius`·`rms_roughness`·`air_wavelength`에 `m`, `photon_energy`와
  Drude–Lorentz 에너지에 `J`. 같은 까닭으로 닫힌 기호 목록에 `F`를 더했습니다(시작 목록에는
  `fF pF nF uF`만 있음). 나머지 메뉴는 모두 시작 표와 같습니다(항목마다 시험함).
- `overlap`은 결과 통계 낱말을 받으므로 `minimum_overlap`, `maximum_overlap`, `mean_overlap`이
  이름입니다. 입력 경계는 `overlap_threshold`입니다.
- 각도는 SI처럼 무차원이지만 단위마다 각도 지수를 기록하므로 suggestion이 `1/cm`를 `rad/m`로
  바꾸는 일은 없습니다. `vacuum_angular_wavenumber`의 정식 단위는 `rad/m`(1/m과 같은 숫자)로
  써서 메뉴에 들어가고 `vacuum_wavenumber`와 겹치지 않게 했습니다.
- `dB`는 따로 차원을 두어, 로그 값이 보통의 비로 바뀌거나 그 반대가 되지 않게 했습니다
  (`vacuum_wavenumber`에 `"2 dB/m"`은 차원 오류).
- 닫힌 목록의 모든 기호는 메뉴에 쓰이지 않아도 아는 단위이므로 `"5 mg"`는 모르는 단위가 아니라
  차원으로 거부됩니다.
- 타당 범위는 항목마다 정한 대로 |값|이나 부호 있는 범위에 적용합니다. 정확히 0인 값은 |값|의
  아래 경계에서 면제됩니다. 벡터의 노름과 텐서의 고유값은 문서 리더의 몫이고, 여기서는 숫자
  하나하나를 따로 보며 복소수는 실수부를 검사합니다.
- **부호 문장**(`Quantity.sign`, 영어·한국어)은 방향 낱말이 붙은 모든 이름, 열·전류·힘의 절점
  반력·하중·균형 항, `heat_flux`, `gauge_pressure`, `traction`, 그리고 복소 물리량에 있습니다:
  `refractive_index`(k ≥ 0이 손실), `relative_permittivity`와 `effective_index`(Im ≥ 0이 손실),
  `resonant_frequency`(Im < 0이면 감쇠), `propagation_loss`, `bend_loss`. 반력은 "구속이 물체에
  가하는" 뜻을 지키고, `ambient_convective_heat_rate`(대류 하중의 주변 항)는 "물체로 들어감"입니다.
  경계에서 합한 보고 값은 모두 `outward_`입니다.
- **통계 정의.** `maximum_displacement`는 절점 변위의 유클리드 노름 가운데 가장 큰 값,
  `maximum_stress`는 요소들에 걸친 면내 직교 응력 성분의 절댓값 가운데 가장 큰 값이며
  (`Quantity.definition`), 둘 다 스칼라입니다. `mean_displacement`는 경계 태그의 변에 걸친 변위의 길이
  가중 평균이며 성분별입니다(다공성 매질 문서에서 하중면의 침하).
- **다공성 매질.** `pore_pressure`(그 `prescribed_`, `initial_` 역할), `volumetric_flux`(`inward_`),
  `fluid_source_density`는 `document` 자리를 가집니다. [다공성 매질 문서](../simcase/porous2d.md)가 이를 씁니다.
- **열전.** `seebeck_coefficient`(V/K, 부호는 어느 쪽이든)는 `material`과 `document` 자리를 가집니다.
  [열전 문서](../simcase/thermoelectric3d.md)가 씁니다. physmat에는 그 값이 없습니다. 그 문서의 접촉은
  `electrical_contact_conductance`와 `thermal_contact_conductance`를 씁니다.
- **셀마이어 파라미터** `constant`(A, 타당 범위 ≥ 1), `strength`(Bᵢ ≥ 0),
  `resonance_wavelength`(`nm um m`), `resonance_wavelength_squared`(Cᵢ, `nm^2 um^2 m^2`)는
  `scope`가 `refractive_index` 모델 `sellmeier`이며 차원 힌트에서 밝히지 않습니다.
- 균형 결손(`heat_rate_imbalance`, `current_imbalance`, `electric_power_imbalance`,
  `force_imbalance`), 절점 전류와 힘, `stiffness_energy_functional`(전체 변형률의 ½ uᵀKu. 저장된
  탄성 에너지가 아님), `minimum_triangle_angle`(rad), 모드 추적 설정과 근거, 정규화하지 않은
  모드 필드와 질량 정규화한 모드 필드의 출력 항목이 있습니다. `target_frequency`는 > 0이고,
  `subdivision_count`는 벡터(개수 2개 또는 3개)이며, 결과 요약이 되풀이하는 입력은 모두
  `result`에도 둡니다(`heat_transfer_coefficient`, `body_force_density`, `traction`,
  `gauge_pressure`, `target_frequency`, `mode_count`, `pml_` 설정, 추적 문턱값,
  `beam_waist_radius`, `position`).
- **표시 묶음**(`display_groups()`): `length`는 모든 길이 물리량 이름과 맨 형상 숫자를 담고,
  단위는 `LENGTH_UNITS` 가운데 하나입니다. 문서의 `display_units`는 묶음이나 물리량을 지정합니다.
- **라이브러리 기준 온도.** 내장 재료마다 광학 데이터의 온도를 `Material.datum_temperature`(K)로
  밝히고, 출처가 밝히지 않으면 `datum_assumed`입니다([physmat 개요](overview.md#내장-재료)).

## 형상 피코미터 격자

`length_to_pm(value, length_unit)`은 형상 길이를 부호 있는 int64 피코미터 격자에 올립니다.
맨 형상 숫자는 `length_unit`(`pm nm Angstrom um mm cm m in mil`, 모두 pm의 정수배)로 읽고,
자기 단위가 붙은 물리량 문자열(`"0.5 nm"`)은 그 단위로 읽습니다. 정확한 값을 짝수 쪽으로 한
번 반올림합니다. 1e-3 pm 미만의 이동은 `I-PM-ROUNDING`(`0.30000000000000004` 같은 이진 잡음),
그 이상은 `W-PM-ROUNDING`이며 둘 다 쓴 값, 저장한 값, 이동량을 밝힙니다. `pm_to_m(k)`는
`float(Fraction(k, 10**12))`이므로 `mm` 구성 요소에 `100`으로 쓴 꼭짓점은 정확히 `0.1`이
됩니다. 약 ±9.2e6 m를 넘는 값은 `E-DOMAIN`입니다.

## Python API

| 이름 | 쓰임 |
|---|---|
| `q(value, quantity)` | SI float. `UnitError`를 일으키고 `UnitWarning`을 냄 |
| `q_array(values, quantity)` | 단위 붙은 배열, 무차원 배열, 물리량 문자열 목록의 SI 목록 |
| `convert(value, quantity, path=...)` | `value`, `exact`(Fraction), `unit`, `text`, `diagnostics`, `number_text`, `unit_text`를 가진 `Conversion`. 잘못된 값에 예외를 일으키지 않음 |
| `convert_array(values, quantity, path=...)` | `values`, 항목마다의 `Conversion`, 모든 진단을 가진 `ArrayConversion`. 잘못된 값에 예외를 일으키지 않음 |
| `convert_complex(value, quantity, path=..., allow_gain=False)` | exp(−iωt)의 `ComplexConversion`: 실수 값, `{re, im}`, `{n, k}`. 수동 재료에는 `E-GAIN` |
| `is_quantity_text(s)` | 숫자, 공백, 두 표 가운데 하나의 단위 |
| `format(value, quantity, unit)` | 정확히 `value`로 되돌아오는 가장 짧은 숫자로 쓴 물리량 문자열 |
| `quantity(name)`, `menu(name)`, `names()` | 등록부 조회. `Quantity` 객체는 읽기 전용이며 그 이름의 `rank`, `places`, `sign`, `definition`, `scope`를 줌 |
| `display_groups()` | 표시 묶음(읽기 전용) |
| `normalize(text)` | 문자 대응표, 붙임 형태, 공백 규칙 |
| `length_to_pm(value, length_unit)`, `pm_to_m(k)` | 형상 격자 |
| `exact_number(value)` | 십진 리터럴 문자열이나 맨 숫자의 정확한 `Fraction`(물리량 읽기와 같게 읽음). double 범위를 한참 벗어나면 `None` |
| `generate_tables()` | `quantities.json`에서 만든 `unit_tables.json` 텍스트 |
| `Diagnostic`, `Fix`, `Suggestion`, `DIAGNOSTIC_CODES` | 진단. `Fix.patch(pointer)`는 JSON Patch 연산 하나 |

`format`과 `names`는 `__all__`에 없으므로 `from physmat.units import *`가 내장 `format`이나
`physmat.names`를 가리지 않습니다. `units.format(...)`, `units.names()`처럼 모듈 이름을 붙여
부릅니다. `pm_to_m`은 정수(`int`나 numpy 정수)만 받습니다.

`exact_number(value)`는 물리량 읽기의 리터럴 값을 공개한 것으로, 맨 숫자의 정확한 값이 필요한 다른 모듈의
읽기가 씁니다(simcase의 버전 1 형상은 맨 숫자와 식의 리터럴을 이것으로 읽습니다). 10의 거듭제곱을 계산 전에
글에서 읽으므로 너무 큰 리터럴의 `Fraction`이나 `Decimal`을 만들지 않습니다. ±1000을 넘거나, 1100비트를 넘는
정수거나, 유한하지 않은 float나 `Decimal`이면 `None`을 돌려줍니다. ASCII 십진 리터럴이 아닌 글(`"1e"`, `"0x10"`,
`" 1 "`, `"1_000"`, `"NaN"`, ASCII가 아닌 숫자, `""`)은 `ValueError`, `bool`이나 다른 형은 `TypeError`를
일으킵니다. float는 JSON 글처럼 가장 짧은 repr로 읽습니다: `exact_number(0.1) == Fraction(1, 10)`.
소수점 앞이나 뒤의 숫자가 `MAX_LITERAL_DIGITS`(4300)개를 넘는 글은 `LiteralTooLong`을 일으킵니다. 이것은
`ValueError`이며 `digits`, `side`, `limit`에 개수를 담습니다(메시지에는 글이 아니라 개수만 나옵니다). 숫자는
변환 전에 글에서 셉니다. 4300은 숫자 글을 정수로 바꿀 때 Python이 두는 한도로, `exact_number`가 생기기 전에
`Fraction(text)`가 따르던 한도이므로 그때 읽던 리터럴은 하나도 거부하지 않습니다. 숫자 한도는 글에만
적용됩니다. Python `Decimal`은 `Fraction`이 숫자 한도 없이 읽던 대로 10의 거듭제곱만 제한하므로, 숫자가 많은
`Decimal`은 끝까지 읽습니다. JSON 요청은 JSON 읽기가 먼저 수의 길이를 제한하므로 이런 값을 넘기지 않습니다. 수량 글의 숫자 부분에도
같은 한도가 적용되며, 숫자를 변환하고 단위를 찾기 전에 셉니다: `convert("0.<숫자 4301개> um", "length")`는
개수만 담은 `E-DOMAIN`("a number with 4,301 digits after its point; at most 4,300 are read on each
side")을 주고 글을 되풀이하지 않습니다.

`import physmat.units`는 표준 라이브러리만 있으면 됩니다. 이제 `physmat`은 다른 하위 모듈과
이름을 처음 쓸 때 읽으므로 numpy와 scipy는 재료 모듈만 가져옵니다.

## 검사

`tests/physmat/test_units.py`는 구현 전에 정한 검사를, 등록부와 따로 쓴 정확한 SI 계수 표에
대해 구현합니다.

| 검사 | 시험 |
|---|---|
| R1 모든 메뉴의 모든 단위가 표본 10진수를 `float(Fraction(text) × factor)`(+ `degC` 오프셋)와 비트까지 같게 바꿈. `"200 GPa"`, `"200000 MPa"`, `"2e11 Pa"`가 같고 `"25 degC"` == 298.15 | `test_r1_*` |
| R2 `str.casefold()`로 같은 두 철자를 가진 메뉴가 없음 | `test_r2_*` |
| R3 고정 표가 생성기 출력과 바이트까지 같고, 해시 시드가 달라도 같음 | `test_r3_*` |
| R4 문자 대응표의 모든 항목, 위 첨자, 공백을 표로 시험. NFKC 없음 | `test_r4_*` |
| R5 알려진 거부 목록의 모든 항목이 그 코드와 읽는 법을 냄. 설계가 이름을 든 철자는 모두 고정해 시험 | `test_r5_*` |
| R6 복합 단위 안의 `degC`는 값을 지키는 K fix와 함께 거부, 온도차는 suggestion만이고 fix는 없음 | `test_r6_*` |
| R7 `thermal_conductivity`의 `"58 MS/m"`가 `electrical_conductivity`를 밝힘. 힌트를 정확히 시험 | `test_r7_*` |
| R8 `"1e400 Pa"`와 `"1e-330 m"`는 `E-DOMAIN` | `test_r8_*` |
| R9 numpy와 scipy를 막아도 표준 라이브러리만으로 동작 | `test_r9_*` |
| R10 `q()`는 float, `q_array()`는 목록. 맨 숫자는 무차원 물리량에만 | `test_r10_*` |
| R11 정식 단위가 메뉴에 있고, 메뉴의 모든 단위가 물리량의 차원을 가짐. 모든 메뉴가 시작 표와 같음 | `test_r11_*` |
| R12 기존 physmat 시험이 바뀌지 않고 통과함 | `test_r12_*` |
| 문서 리더를 위한 등록부 추가: 새 이름마다 단위와 쓰이는 곳, 리더의 코드, 방향 낱말이 붙은 모든 이름의 부호 문장, 통계 정의와 계수, 반정수 지수의 출력 단위, `length` 표시 묶음, 접두어를 바꾼 입력 복합 단위를 읽는 법과 함께 거부(모르는 단위가 되지 않음), `convert_array`, `convert_complex`와 `E-GAIN`, 라이브러리 기준 온도, 잘못된 이름 필드를 생성기가 거부 | `test_p2_*` |

이 파일에는 우선순위 규칙마다, 내는 코드마다 시험이 하나씩 있으며 fix, suggestion(모든
suggestion이 보여 준 SI 값으로 되돌아옴), 메시지, 타당 범위, pm 격자, numpy 입력, 호출한 쪽의
decimal 컨텍스트, 모든 메뉴 단위의 `format` 왕복, 깨진 `unit_tables.json`의 복구도 검사합니다.

```bash
python -m pytest -q tests/physmat
```

## 아직 하지 않은 것

- 변환기는 `simcase`만 부릅니다. 그 형식 0.3 읽기(슬롯 표, 10진수를 보존하는 JSON 읽기·쓰기, 성분
  객체, 범위, 모델 계수, `accept`를 가진 주석 값과 함께; [문서 형식 0.3](../simcase/document_format.md))이며,
  모든 `simcase` 문서 종류와 Studio가 이것으로 읽습니다. `galerkin`과 `sipi`는 아직 부르지 않습니다. JSON
  Schema, 표, 임피던스, 생성 문서 표는 아직 하지 않았습니다.
- 값 여러 개가 필요한 검사(음속, 섭씨를 켈빈으로 쓴 값, 메시 추정 등)와 `E-SPECTRAL`,
  `E-BASIS`는 여기에 없습니다.
- `result`에 둔 되풀이 입력 목록은 2단계 명세가 대응시킨 결과 요약에서 왔습니다. 모든 문서 종류가 바꾼
  결과와 대조하고, `tests/simcase/test_units_closure.py`가 배포 예제 요약이 되풀이하는 물리량마다 검사합니다.
- 메시지는 영어입니다. 등록부는 모든 코드에 영어·한국어 제목을 둡니다. 유니코드 표시
  형태(`µm`, `°C`, `W/(m·K)`)와 표시 프로필은 여기에 없습니다.
- 물리 상수, 같은 단위 쌍 목록, 결합 표는 아직 등록부에 없고, 항목에 `display`,
  `depth_exponent`, `not_to_be_confused_with` 필드도 아직 없습니다(표시 형태와 적분 기준은 나중에
  옵니다).
- 등록부에서 뺀 것: `design_velocity`(단위가 파라미터에 따라 다름), `huray_populations`(거칠기
  항목의 목록), 공진기 커널 계수(내부용).
