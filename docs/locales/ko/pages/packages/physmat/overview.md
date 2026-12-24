# physmat — 물리 솔버용 재료 물성

[English](../../../../../packages/physmat/overview.md) | **한국어**

[영어·한국어 문서와 번역 상태](https://github.com/fieldalgo/openphysics/blob/main/docs/locales/ko/pages/index.md)

우선 광학 분산(파장에 따른 복소 굴절률 및 유전율)을 제공하며, 향후 다중물리 솔버에 필요한 열·기계 상수를 담을 자리도 갖추고 있습니다. 솔버와 독립적입니다. numpy + scipy를 사용하며 refractiveindex.info 데이터베이스를 읽을 때는 PyYAML도 사용합니다.

```python
import numpy as np, physmat

si = physmat.material("Si")       # exact names (physmat.names()): no case folding, no aliases
si.refractive_index(vacuum_wavelength=1.55e-6)        # (3.4777+0j): n + i k, the vacuum wavelength in m
si.relative_permittivity(vacuum_wavelength=1.55e-6)   # (n + i k)^2, exp(-i w t) convention: Im >= 0 is loss
si.source                         # 'C. D. Salzberg and J. J. Villa, J. Opt. Soc. Am. 47, 244 (1957) ...'
si.valid_vacuum_wavelength        # (1.357e-06, 1.104e-05) m: evaluating outside raises OutOfRange
si.property("thermal_conductivity", temperature=300.0)   # 148.0 W/(m K); the temperature in K is required
physmat.material("Cu").property("thermal_conductivity", temperature=77.0)   # 544: Hust & Lankford 1984, RRR 100

au = physmat.material("Au")       # Johnson & Christy 1972 table
au.refractive_index(vacuum_wavelength=np.array([6e-7, 8e-7]))   # arrays too; at 800 nm 0.154 + 4.908j

# your own material: an optical model of a form a document accepts, in SI
glass = physmat.Material("my glass", physmat.constant_model(refractive_index=1.5))
silica = physmat.Material("my silica", physmat.sellmeier_model(
    strength=[0.6961663, 0.4079426, 0.8974794],                 # Malitson 1965, fused silica
    resonance_wavelength=[0.0684043e-6, 0.1162414e-6, 9.896161e-6],   # m (or resonance_wavelength_squared, m²)
    valid_vacuum_wavelength=(0.21e-6, 3.71e-6)))
```

refractiveindex.info 데이터베이스는 따로 내려받아야 합니다. 경로를 내려받은 폴더로 바꾸거나 `physmat.rii.Database.download()`을 쓰세요.

```python
# the full refractiveindex.info database (3500+ records, CC0 1.0)
db = physmat.rii.Database("/path/to/refractiveindex.info-database")   # or Database.download()
db.search("silicon nitride")                  # -> entries (shelf, book, page, name)
rec = db.load("main/Si3N4/Luke")
physmat.Material("Si3N4 (Luke)", rec.dispersion).refractive_index(vacuum_wavelength=1.55e-6), rec.references
```

## SI 인수

모든 물리량 인수는 물리량 등록부의 이름을 쓰는 키워드 전용 인수이며 SI 단위로 받습니다. `vacuum_wavelength`는 m(숫자 또는 배열), `temperature`는 K, `absolute_pressure`는 Pa, 몰분율과 그 밖의 무차원 값은 숫자입니다. 물리량을 문자열로 주면 `TypeError`("SI numbers only; convert with physmat.units.q('1550 nm', 'vacuum_wavelength')")가 납니다. 텍스트는 [`physmat.units.q`](units.md)로 바꾸세요. 차원 있는 기본값은 없습니다. 속성은 `temperature`가 필요하고(`property("density", temperature=293.15)`), Ciddor 공기의 네 조건도 모두 필수입니다.

광학 모델은 출처와 refractiveindex.info 데이터베이스가 적은 대로 마이크로미터로 계산합니다. `refractive_index`와 `relative_permittivity`는 진공 파장을 원소마다 십진 규칙 `float(Fraction(repr(x)) * 10**6)`으로 그 마이크로미터 double로 바꾼 뒤 모델을 그대로 계산합니다. 유효숫자 15자리 이하로 쓴 값이면 이것은 정확한 십진값의 마이크로미터 double입니다(`1.45e-06` m는 1.45 µm가 되고, `1.45e-06 * 1e6`이면 1.4500000000000002). 그래서 nm, µm, m 중 무엇으로 쓴 파장이든 같은 결과를 냅니다. `valid_vacuum_wavelength`는 같은 규칙으로 모델의 범위를 m로 줍니다. 범위 밖으로 외삽하는 공개 스위치는 없습니다.

모델 자체, 마이크로미터·전자볼트 도우미(`ev_to_um`, `um_to_ev`, `HC_EV_UM`), Drude–Lorentz 적합 `fit_drude_lorentz`, °C·ppm으로 쓴 Ciddor 식, Hust–Lankford 모델은 내부 이름공간 `physmat.kernels`("internal, consistent units")입니다. API가 아니며 어느 릴리스에서든 바뀔 수 있습니다. `simcase`는 자체 마이크로미터 double로 이들을 호출하므로 `physmat`을 자기와 같은 버전으로 고정합니다. 라이브러리의 속성 키(`density`, `specific_heat`, `thermal_expansion`, `thermo_optic_dn_dT`, …), 그 단위 문자열, datum 필드는 0.0.2 이후의 재료 단계까지 지금 이름을 유지합니다.

## 단위와 물리량 등록부

`physmat.units`는 OpenPhysics 단위 규칙의 물리량 등록부이자 정확한 단위 변환기입니다.
`physmat.units.q("200 GPa", "youngs_modulus")`는 `2e11`(Pa)이고, 압력에 쓴 `"10 mPa"`는 이름을 밝혀 거부합니다. Python 표준 라이브러리만 씁니다. `simcase`는 이 모듈로 문서를 읽고, 이 페이지의 함수는 그 이름으로 SI 값을 받습니다(`si.refractive_index(vacuum_wavelength=q("1550 nm", "vacuum_wavelength"))`). [physmat.units](units.md)를 보세요.

## 내장 재료

이름은 정확히 맞춥니다(`physmat.material("SiO2")`). 괄호 안의 다른 이름은 각 레코드의 `aliases`에 데이터로만 남아 있습니다.

| 이름 | 모델 | 출처 |
|---|---|---|
| vacuum (air) | n = 1 | 정의 |
| standard_air (standard air, Ciddor air) | Ciddor 식 0.3–1.69 µm; 지정한 온도·압력·습도·CO2에서의 n(λ) | Ciddor 1996, 출판된 식으로 계산(저장 데이터 없음) |
| SiO2 (실리카, 용융 실리카) | Sellmeier 0.21–6.7 µm | Malitson 1965, refractiveindex.info 경유(CC0) |
| Si (실리콘) | Sellmeier 1.357–11.04 µm | Salzberg & Villa 1957, refractiveindex.info 경유(CC0) |
| Si_visible | n,k 표 0.25–1.45 µm | Green 2008, refractiveindex.info 경유(CC0) |
| Si3N4 (질화규소) | Sellmeier 0.31–5.5 µm | Luke et al. 2015, refractiveindex.info 경유(CC0) |
| GaAs, InP, Ge | Sellmeier | Skauli 2003, Pettit & Turner 1965, Burnett 2016, refractiveindex.info 경유(CC0) |
| Al2O3 (사파이어), MgF2, CaF2, LiNbO3, TiO2 | Sellmeier / 식 4 | Malitson & Dodge 1972, Dodge 1984, Malitson 1963, Zelmon 1997, DeVore 1951, refractiveindex.info 경유(CC0) |
| Au, Ag, Cu | n,k 표 0.19–1.94 µm | Johnson & Christy 1972, refractiveindex.info 경유(CC0); Cu 열전도율 λ(T): Hust & Lankford 1984, RRR 100 |
| Al | n,k 표 0.2–12 µm | Rakić 1995, refractiveindex.info 경유(CC0); 열전도율 λ(T): Hust & Lankford 1984, RRR 100 |
| H2O (물) | n,k 표 0.2–200 µm | Hale & Querry 1973, refractiveindex.info 경유(CC0) |

Si, SiO2, Si3N4 및 금속에는 실온 밀도, 열전도율, 비열, Young 계수, Poisson 비, 열팽창계수, 열광학계수가 편람 수준의 시작값으로 붙어 있습니다. 각 값은 `source` 문자열을 갖습니다. 실제로 의존하기 전에 확인하세요. 예외는 Cu와 Al의 열전도율로, 출판된 식에서 계산한 온도의 함수입니다([아래](#금속-열전도율의-온도-의존성-hust--lankford-1984)).

각 레코드는 광학 데이터의 온도도 `Material.datum_temperature`(K)로 밝힙니다. 값은 그 레코드의 refractiveindex.info 레코드(`tools/rii-revision.txt`에 고정한 데이터베이스 리비전)가 주는 대로입니다. 출처가 "상온"이라고만 하거나 온도를 주지 않으면 `datum_temperature`는 `None`이고 `datum_assumed`가 True이므로, 문서 리더가 그 가정을 알릴 수 있습니다(단위 규칙 답 3.8). `vacuum`은 둘 다 아닙니다. n = 1은 어느 온도에서나 성립합니다. `ciddor_air(...)`는 만든 조건의 `temperature`를 밝힙니다.

| 기준 온도 | 레코드 |
|---|---|
| 288.15 K (15 °C) | `standard_air` |
| 292.15 K (19 °C) | `MgF2` |
| 293.15 K (20 °C) | `SiO2`, `Al2O3` |
| 294.15 K (21 °C) | `LiNbO3` |
| 295 K | `Ge`(데이터베이스 조건) |
| 295.15 K (22 °C) | `GaAs` |
| 297.15 K (24 °C) | `CaF2` |
| 298.15 K (25 °C) | `H2O` |
| 299.15 K (26 °C) | `Si` |
| 300 K | `Si_visible` |
| 가정("상온"이거나 밝히지 않음) | `Si3N4`, `InP`, `TiO2`, `Au`, `Ag`, `Cu`, `Al` |

## 열·기계 물성 레코드 (출처 있음, 293.15 K)

`physmat.thermomechanical_names()`는 패키징·구조용 재료 28종의 레코드를 나열합니다. 이 레코드에는 **광학 모델이 없고**
밀도, 열전도율, 비열, 영률, 푸아송 비, 선팽창 계수를 기준 온도 **293.15 K**(유체는 101.325 kPa)의 상수로 줍니다.
`physmat.material`은 광학 레코드와 마찬가지로 정확한 이름으로 찾습니다.

```python
cu = physmat.material("copper")
cu.property("thermal_conductivity", temperature=293.15)   # 396.9 W/(m K)
e = cu.properties["youngs_modulus"]
e.value, e.unit, e.reference_temperature                  # 1.235e11, 'Pa', 293.15
e.source                                                  # primary citation and its URL
e.condition                                               # the source's own condition ('room temperature')
e.cross_check                                             # second source, its value, the relative spread
e.relative_uncertainty                                    # 0.0597
cu.description                                            # grade, anisotropy, what the single value means
```

정상 열전도 문서는 `"physmat:copper"`로 이 레코드를 씁니다([열 영역](../simcase/thermal_regions2d.md)).
요약에는 값과 기준 온도, 불확도가 나오고, 같은 숫자를 로컬 레코드에 직접 적은 문서와 결과가 비트 단위로 같습니다.

**이름이 비슷한 두 레코드는 서로 다른 레코드입니다.** `Si`, `Cu`(그리고 SiO2, Al, Au, Ag, H2O)는 광학 레코드이며
핸드북 수준 상수를 바꾸지 않고 그대로 둡니다. `silicon`, `copper`, `fused_silica`, `aluminum`, `gold`, `silver`,
`liquid_water`는 출처가 있는 열·기계 레코드이며 광학 모델이 없습니다.

**값이 들어간 규칙.** 각 값에는 1차 출처(NIST 공개 데이터, 동료 심사 측정, 사실 하나로 인용한 표준·핸드북, 가공·범용 재료는
제조사 데이터시트로 표시)와 독립된 두 번째 출처가 있습니다. 두 값의 상대 차이 `s`(푸아송 비는 절대 차이)를 값을 모으기 전에
정한 재료 등급·물성별 허용폭과 비교합니다.

| 등급 | ρ | k | c_p | E | ν (절대) | α |
|---|---|---|---|---|---|---|
| R 기준 유체 | 0.5 % | 2 % | 1 % | | | |
| M 규격이 있는 금속 | 1 % | 10 % | 3 % | 5 % | 0.02 | 5 % |
| A 가공 합금(솔더, 구조용 강) | 2 % | 15 % | 5 % | 15 % | 0.03 | 10 % |
| C 세라믹, 반도체, 유리 | 2 % | 15 % | 5 % | 10 % | 0.03 | 15 % |
| G 범용 폴리머·복합재 | 5 % | 30 % | 15 % | 30 % | 0.05 | 30 % |

허용폭 안이면 1차 출처 값이 그대로 들어갑니다(평균이 아님). 허용폭의 1–2배이면 *wide* 표시와 함께 들어가고(`cross_check`에
적힘), 2배를 넘거나 독립된 두 번째 출처가 없으면 들어가지 않으며 레코드에 그 물성이 없습니다. `relative_uncertainty`는
`s`(ν는 `s`를 값으로 나눈 것)와 1차 출처가 밝힌 불확도 중 큰 값입니다. 두 출처가 같은 숫자를 주고 1차 출처가 불확도를 밝히지
않으면 0이며, 이는 두 출처가 일치한다는 뜻일 뿐 값이 정확하다는 뜻이 아닙니다. 처음 23종에서 판정한 값 132개 중
90개가 들어갔고, 15개가 *wide*로 들어갔으며, 27개는 들어가지 않았습니다. 나중에 더한 5종(tungsten부터 pet까지)에서
판정한 값 30개 중 18개가 들어갔고, 3개가 *wide*로 들어갔으며, 9개는 들어가지 않았습니다.

| name | class | ρ kg/m³ | k W/(m K) | c_p J/(kg K) | E GPa | ν | α 10⁻⁶/K |
|---|---|---|---|---|---|---|---|
| `copper` | M | 8960 | 396.9 | 389.1 | 123.5 w | 0.35 | 16.57 |
| `aluminum` | M | 2699 | 237 | 897.1 | 71 | 0.345 | 23 |
| `aluminum_6061_t6` | M | 2700 | 154.3 | 942.9 w | 70.36 | 0.33 | 22.64 |
| `gold` | M | 19320 | 318 | 129.1 | – | – | 14.1 |
| `silver` | M | 10500 | 429 | 235 | – | – | 19.2 |
| `nickel` | M | 8902 | 90.9 | 442.6 | 197 | 0.296 w | 12.6 w |
| `tin` | M | 7310 | – | 222 | – | – | 20.5 w |
| `sac305` | A | 7370 | 61 | – | – | – | 21.9 |
| `stainless_steel_304` | M | 7945 | 15.12 | – | 199.5 | 0.287 | 15.38 |
| `structural_steel` | A | 7850 | 53.33 w | – | 210 | 0.3 | 12.16 |
| `ti6al4v` | M | 4424 | 7.363 w | 564.8 | 113.8 | 0.342 w | – |
| `silicon` | C | 2329 | 148 | 712.1 | 162.7 | 0.2228 | 2.555 |
| `fused_silica` | C | 2203.3 | 1.367 | 772 | 72.7 | 0.16 | 0.5239 |
| `alumina_96` | C | 3700 | 24 | 780 | 320 | 0.23 | 7.2 |
| `aluminum_nitride` | C | 3300 | 170 | 734.3 | 320 | 0.21 | 4.6 |
| `silicon_carbide` | C | 3160 | – | 715 w | 415 | 0.16 | – |
| `fr4_in_plane` | G | 1850 | 0.8512 | 976.8 w | 25.81 | – | 11.76 |
| `fr4_through_thickness` | G | 1850 | 0.5958 w | 976.8 w | – | – | 42.72 |
| `polyimide` | G | 1420 | 0.1907 w | – | 2.5 w | 0.34 | – |
| `epoxy_mold_compound_generic` | G | 2020 | 0.9 | – | 27 | – | – |
| `underfill_generic` | G | – | – | – | 11.5 w | – | 25 |
| `dry_air` | R | 1.20457 | 0.02587 | 1006 |  |  |  |
| `liquid_water` | R | 998.207 | 0.598 | 4184 |  |  |  |
| `tungsten` | M | 19300 | 173 | 132.4 | – | – | 4.49 |
| `molybdenum` | M | 10220 | 138 | 246 | – | – | 5.07 w |
| `brass_c26000` | M | – | 121.2 | 376.8 | 110.3 | – | 19.98 |
| `zirconia_3y` | C | 6070 | 3 w | – | 200 | 0.3 | 10.5 w |
| `pet` | G | 1390 | 0.1548 | 1172 | – | – | 17 |

`w`: *wide*로 들어감. `–`: 들어가지 않음(1차 출처나 독립된 두 번째 출처가 없거나, 두 출처 차이가 허용폭의 2배를 넘음; 데이터
파일의 `not_entered`에 숫자와 사유를 남김). 유체는 열 물성만 있습니다.

**나중에 더한 5종.** `tungsten`과 `molybdenum`의 밀도는 NIST SRD 126(두 번째: LANL), 열전도율은 Ho, Powell & Liley
1972의 298.2 K 값, 열팽창은 NBS Monograph 29의 293 K 값(둘 다 두 번째: WebElements)이고, 비열은 White & Collocott
1984의 300 K 값(텅스텐) 또는 NBS Monograph 21의 300 K 값(몰리브덴)이며 두 번째는 NIST-JANAF의 298.15 K 단일 값입니다.
영률과 푸아송 비는 1차 출처를 찾지 못해(WebElements 값만 있음, `not_entered`에 남김) 넣지 않았습니다.
`brass_c26000`(카트리지 황동 CuZn30)은 Copper Development Association 합금 페이지가 1차, Wieland M30 데이터 시트가
두 번째입니다. 밀도는 넣지 않았고(8.53 대 8.82 g/cm³, 3.3 %), 푸아송 비도 넣지 않았습니다(출처 하나).
`zirconia_3y`는 Kyocera Fineceramics Europe FZM/K와 Morgan Nilcra 3Y-TZP 데이터 시트입니다. 비열은 넣지 않았고
(400 대 500 J/(kg K)), 열전도율은 20 °C의 3.0 W/(m K)를 100 °C의 2.5와 비교했으며, 팽창 계수는 20–1000 °C와
25–400 °C의 평균입니다(둘 다 *wide*). `pet`(이축 연신 필름)은 DuPont Teijin Mylar 기술 자료 H-37232-3이 1차,
Mitsubishi Polyester Film의 Hostaphan 자료가 두 번째이며, 탄성률과 푸아송 비는 출처가 하나씩이라 넣지 않았습니다.
황동·지르코니아·PET 값은 생산자의 전형값이고, 황동과 지르코니아의 팽창 계수는 `condition`에 적은 범위의 평균입니다.

**단일 값의 의미와 한계.**

- 각 값은 상수이며 `property(key, temperature=T)`는 모든 `T`에서 같은 값을 돌려줍니다. 약 293 K의 값이고(출처의 조건,
  290–300 K는 `condition`에 있음), 온도에 크게 바뀌는 물성이 있습니다. 실리콘의 열전도율은 300 K에서 400 K로 가면 약
  30 % 줄고, 폴리머·적층판·몰드 컴파운드·언더필은 유리 전이에서 급변합니다(값은 Tg 아래). 상온에서 멀면 로컬 레코드(문서가
  받는 경우 온도 표)를 쓰세요.
- 일부 팽창 계수는 구간 평균입니다(alumina_96과 aluminum_nitride는 40–400 °C, sac305는 20–100 °C, `condition`에 적힘).
  나머지는 293 K의 순간 값입니다.
- 등방성 값만 있습니다. `silicon`은 단결정 상수의 등방 다결정(Voigt–Reuss–Hill) 평균이며 특정 결정 방향 값이 아닙니다.
  FR-4는 면내·두께 방향 두 레코드입니다. 주석은 이방성이고(평균값) 286.2 K 아래에서 회색 주석으로 바뀝니다.
- 범용·가공 재료(`sac305`, `structural_steel`, `fr4_*`, `polyimide`, `epoxy_mold_compound_generic`,
  `underfill_generic`, `alumina_96`, `aluminum_nitride`, `silicon_carbide`)는 등급·필러·공정에 따라 다르며, 출처에
  제품명이 있습니다. 적층판·몰드 컴파운드의 탄성률은 굽힘 또는 DMA 저장 탄성률입니다. 솔더 탄성률은 변형률 속도와 미세조직에
  크게 의존하며, SAC305 출처들이 허용폭을 넘어 달라 탄성률은 들어가지 않았습니다.
- FR-4의 열전도율은 구리가 없는 적층판의 값으로, 면내 0.851, 두께 방향 0.596 W/(m K)입니다. 두께 방향 값은 기판마다
  다릅니다. 읽은 출처는 0.4–0.59를 주고, 더 낮은 값도 보고되지만 그 원문은 읽지 못했습니다. 비열은 인쇄 기판 적층판에 대해
  약 10 % 클 수 있고, 그 자체로 의심스러운 두 번째 출처가 맞는다면 29 % 큽니다.
- `aluminum_6061_t6`의 비열은 5 %쯤 큰 것으로 보입니다. 식의 오차가 5 %라고 적혀 있고, 두 번째 출처는 896 J/(kg K)입니다.
  `structural_steel`의 열전도율은 측정값이 아니라 EN 1993-1-2의 설계 식이며, 탄소강의 값은 그 양쪽에 있습니다. 데이터 파일의
  각 레코드 `remarks`에 출처와 함께 같은 내용이 있습니다.
- 니켈의 탄성률은 자화 상태에 따라 다릅니다(값은 탈자 상태).

## 온도 표 (출처 있음, 선형, 외삽 없음)

`physmat.temperature_table_names()`는 물성이 출처 자체의 온도별 표인 레코드를 나열합니다:
`copper_vs_temperature`와 `aluminum_vs_temperature`(잘 풀림 처리한 고순도 금속의 열전도율과
전기전도도, 150 K부터 녹는점까지, 그리고 구리의 비열 300 K부터 1300 K까지), `silicon_vs_temperature`(비열,
298.15 K부터 1600 K까지), `tungsten_vs_temperature`(열전도율 150 K부터 3400 K까지, 비열 300 K부터 3000 K까지, 전기전도도 200 K부터
3600 K까지).
이름이 새것이라 `copper`, `aluminum`과 다른 레코드의 값과 뜻은 그대로입니다.
`physmat.material`이 정확한 이름으로 찾습니다.

```python
k = physmat.material("aluminum_vs_temperature").properties["thermal_conductivity"]
k(temperature=500.0)            # 236.0 W/(m K): 표에 있는 점
k(temperature=[300.0, 336.6])   # 출처의 점 사이에서 선형
k.value.range_k                 # (150.0, 933.52): 값을 주는 온도는 이 범위뿐
k.value.points                  # 출처의 점(SI: K, W/(m K))
k(temperature=1000.0)           # OutOfRange: 온도 표는 외삽하지 않음
k.source, k.cross_check, k.relative_uncertainty
```

- **모형.** 출처의 점 사이에서 온도에 선형이고, 표에 있는 온도에서는 인쇄된 값을 줍니다. 처음과 마지막
  점 밖에서는 `physmat.OutOfRange`, NaN에는 `ValueError`를 냅니다. 외삽하거나 끝값에 묶는 선택지는 없습니다.
- **값.** 각 점은 인쇄된 값을 십진 규칙으로 바꾼 것입니다(`float(Fraction(text) * Fraction(scale))`,
  여기서는 W/(cm K) × 100). 몰 비열은 인쇄된 J/(mol K)를 정확한 배율 1000/M으로 둡니다. M은 출처가 쓰는
  몰질량입니다(White & Collocott가 밝힌 구리 63.54 g/mol, 텅스텐 183.85 g/mol, Desai가 밝힌 규소 28.0855 g/mol).
  모든 표를 쪽 이미지와 독립 OCR 또는 PDF 텍스트 층으로 두 번 읽었고, 어긋난 곳은 300 dpi 확대로 정했습니다.
- **표가 들어가는 기준.** 상수와 같습니다. 두 번째 출처를 그 출처의 범위 안에 있는 표의 온도에서 위의
  등급 허용오차와 비교해, 허용오차 안이면 들어가고, 두 배까지는 *넓음*으로 들어가며, 그보다 크거나 독립
  두 번째 출처가 없으면 들어가지 않습니다(데이터 파일의 `not_entered`에 수치를 남김).
  `relative_uncertainty`는 가장 큰 차이와 출처가 밝힌 불확도 중 큰 쪽입니다. 두 번째 출처가 표이면 두 출처가
  모두 인쇄한 온도(세 개 이상)에서만 비교하고, 보간하지 않습니다.

| 이름 | 물성 | 출처 | 범위 | 두 번째 출처, 가장 큰 차이 | 출처가 밝힌 불확도 |
|---|---|---|---|---|---|
| `copper_vs_temperature` | k | Ho, Powell & Liley 1972, 권장값, p. 332 | 150–1357.6 K, 31점 | Hust & Lankford 1984, RRR 100: 150 K에서 2.41 % (일부 종속) | 상온 근처 ±2 %, 저온·고온 ±4 % (4 % 사용) |
| `aluminum_vs_temperature` | k | Ho, Powell & Liley 1972, 권장값, p. 305 | 150–933.52 K, 23점 | Hust & Lankford 1984, RRR 100: 150 K에서 3.81 %, 900 K까지 비교 (일부 종속) | 상온 아래 ±5 %, 위 ±2–3 % |
| `copper_vs_temperature` | σ | Matula 1979, 전체 비저항, Table 2, p. 1161 | 150–1357.6 K, 20점 | Hust & Lankford 1984 비저항, RRR 100: 1357.6 K에서 4.48 % (일부 종속) | 500 K까지 0.5–1 %, 위 4 % |
| `aluminum_vs_temperature` | σ | Desai, James & Ho 1984, 팽창 보정 비저항, Table 1, p. 1133 | 150–933.52 K, 13점 | Hust & Lankford 1984 비저항, RRR 100: 300 K에서 6.51 %, 900 K까지 비교 (일부 종속) | 400 K 아래 ±1 %, 위 ±2 % |
| `copper_vs_temperature` | c_p | White & Collocott 1984, Table 2, p. 1252 | 300–1300 K, 16점 | NIST-JANAF Cu(cr), 공통 온도 11개: 400 K에서 0.26 % (일부 종속) | 800 K 위 최대 2 %, 아래는 밝히지 않음 |
| `silicon_vs_temperature` | c_p | Desai 1986, Table 5, p. 979 | 298.15–1600 K, 22점 | NIST-JANAF Si(cr), 공통 온도 15개: 500 K에서 1.10 % (일부 종속) | ±3 % |
| `tungsten_vs_temperature` | k | Ho, Powell & Liley 1972, 권장값, p. 408 | 150–3400 K, 59점 | Hust & Lankford 1984, RRR 100: 173.2 K에서 3.14 % (일부 종속) | 300 K 아래 ±5 %, 1500 K까지 ±3 %, 3000 K까지 ±5 %, 위 ±10 % |
| `tungsten_vs_temperature` | c_p | White & Collocott 1984, Table 4, p. 1255 | 300–3000 K, 23점 | NIST-JANAF W(cr), 공통 온도 23개: 2600 K에서 3.11 %, *wide* (일부 종속) | 밝히지 않음(맞춤 rms 1.1 %) |
| `tungsten_vs_temperature` | σ | Desai, Chu, James & Ho 1984, 열팽창 보정 비저항, Table 5, p. 1094 | 200–3600 K, 31점 | Hust & Lankford 1984 비저항(ρ_c 항 포함), RRR 100: 200 K에서 2.87 % (일부 종속) | 300 K까지 ±3 %, 2500 K까지 ±2 %, 그 위 ±3 % |

**전기전도도.** 표는 인쇄된 비저항 ρ(10⁻⁸ Ω m)를 저장하고 σ = 1/ρ를 줍니다. 인쇄된 점 사이에서
ρ가 온도에 선형입니다(`interpolation` `"reciprocal_of_linear"`): 출처가 인쇄한 양에서 선형입니다. σ에서
선형으로 하면 leave-one-out에서 인쇄된 점을 최대 5.1 %(구리), 15.7 %(알루미늄) 벗어나고, ρ에서는 0.33 %,
0.80 %입니다. 전기전도도의 등급 허용오차(금속 10 %)는 이 파일이 비교 전에 정한 것입니다. Hust와 Lankford의
비저항 식(NBSIR 84-3007, Eq. 1.2.5)은 지수 P₂ − P₄로 계산합니다. 인쇄된 대로(P₂ + P₄, P₄ = +1.14, +1.26)
계산하면 모든 온도에서 비저항이 일정해 보고서 자신의 곡선(Fig. 2.3.7, 3.3.7)과 어긋납니다. 이 읽기는
인쇄된 식으로 한 첫 비교가 실패(199 %)한 뒤에 정했고, 그렇게 표시합니다. 텅스텐은 이 식에 보고서의 보정 항
ρ_c = 0.7×10⁻⁸ ln(T/560) exp(−(ln(T/1000)/0.6)²) Ω m(5.3절)를 고유 비저항에 더합니다. 텅스텐 표를 비교하기
전에, 이 읽기가 보고서 자신의 Fig. 5.3.7에서 읽은 값을 적어도 두 개 재현해야 한다고 등록했습니다. RRR 100에서
이 읽기는 200, 300, 500, 1000, 2000 K 모두에서 그림에서 읽은 폭 안에 있고, 인쇄된 P₂ + P₄는 어느 온도에서도 그
안에 들지 않습니다. 텅스텐 표는 녹는점(3660 K) 아래 마지막 고체 점인 3600 K에서 끝나며, 200 K 아래 출처
값은 한 잔류 비저항에만 맞습니다. 온도에서 σ를 평가하는 simcase의 Joule 종류는 로컬 기록
`"electrical_conductivity": "physmat:copper_vs_temperature"`로 이 표를 physmat이 주는 대로 읽습니다
([Joule 가열](../simcase/electric_joule.md)).

알루미늄의 인쇄된 값은 223–250 K에서 2.35 W/(cm K)로 내려갔다가 350–400 K에서 2.40으로 오른 뒤
녹는점까지 내려갑니다. 표는 인쇄된 그대로 둡니다. 150 K(알루미늄)와 100 K(구리) 아래의 출처 값은 한
시편의 잔류 비저항에만 맞으므로 표는 150 K에서 시작합니다. 텅스텐 표도 그렇습니다(200 K 아래 값은 한 잔류
비저항에만 맞음). 텅스텐 열전도율 표는 인쇄된 대로 298.2 K의 1.73 W/(cm K)와 300 K의 1.74를 그대로 둡니다. 비열
표는 NIST-JANAF를 두 출처가 모두 인쇄한 온도의 비교 값으로만 인용하고, JANAF 표를 옮기지 않습니다. 구리 비열 표는
들어간 범위에서 출처의 첫 점인 300 K에서 시작하므로 293.15 K에서는 값을 주지 않습니다.

**한계: 두 번째 독립 출처가 없어 넣지 않은 표.** 상수와 마찬가지로 표도 독립 두 번째 출처가 있어야
들어갑니다. 출처가 하나뿐이면 표시를 붙여서도 넣지 않습니다. 이 이유로 넣지 않은 표: 규소의 온도별 열전도율
(Ho, Powell & Liley 1972, 300–1000 K, ±5 %; 수치는 데이터 파일의 `not_entered`에 남김), 규소의 온도별
열팽창(Swenson 1983), 구리의 560 K 위 열팽창(NIST SRM 736; 293–560 K는 [들어감](#그-밖의-금속)). SAC 솔더의 온도별 탄성률과 유리 전이 전후의
폴리머 물성은 이번 판에 없습니다.

정상 열 문서는 표를 `"physmat:copper_vs_temperature"`로 부릅니다. simcase는 그 점을 로컬 기록과 같은
[온도 표](../simcase/thermal_conductivity_table.md)로 풀이기에 넘깁니다. 정상이든 과도든 어떤 열 문서에서도 로컬 기록이
물성 하나를 표에서 받고(`"thermal_conductivity": "physmat:aluminum_vs_temperature"`) 나머지 물성은 직접 줄 수
있습니다([물성 하나를 physmat에서](../simcase/thermal_conductivity_table.md#물성-하나를-physmat에서)).
이렇게 읽는 것은 인쇄 점 표뿐입니다.

### 구조용 합금

합금 레코드는 `structural_alloy_tables.json`에 있고, 같은 적재기가 읽으며, `physmat.temperature_table_names()`가
원소 표 다음에 나열합니다. 물성 하나는 출처의 인쇄된 점(위와 같음)이거나 **인쇄된 식**입니다. 인쇄된 식은
인쇄된 계수(문자열), 식의 형태(T의 다항식), 출처가 밝힌 범위, SI로 가는 정확한 배율로 저장합니다. 식은 필요할 때
계산하고, 밝힌 범위 밖은 거부하며(`OutOfRange`), 다른 출처와 이어 붙이지 않습니다. 인쇄된 양을 physmat의 양으로
바꾸는 규칙은 닫힌 목록입니다: `identity`; `alpha_from_mean_coefficient`(T_ref부터의 평균 계수 B에서 순간
α = B + (T − T_ref) B′); `alpha_from_density`(밀도 D와 상온 D₀에서 자유 등방 고체의 변형률 (D₀/D)^(1/3) − 1과
α = −D′ D₀^(1/3) / (3 D^(4/3))). 출처가 불확도를 밝히지 않으면 등급 허용 오차를 그렇다고 표시해 보여 줍니다.
값은 독립 두 번째 출처가 있어야 들어갑니다. 1차 출처의 값을 가져왔거나 1차 출처 자신의 참고문헌에 있는 출처는
공유 출처라 세지 않습니다.

밀도는 **밝힌 온도의 값**일 수도 있습니다. 인쇄된 값, 정확한 배율, 출처가 밝힌 온도를 저장합니다. 값은 위의 상수
레코드처럼 그 `reference_temperature`를 가진 상수로 돌려주며, 온도 의존성은 나타내지 않습니다. 온도를 숫자로
밝히지 않은 출처(예: "상온")는 그 글을 그대로 두고 숫자로 바꾸지 않습니다. 그런 출처는 두 번째 출처로만 쓸 수
있습니다. 두 값은 상수처럼 비교하며, 온도 차이는 보정하지 않습니다.

| 이름 | 물성 | 출처 | 범위 | 두 번째 출처, 최대 차이 | 밝힌 불확도 |
|---|---|---|---|---|---|
| `stainless_steel_316l_vs_temperature` | c_p | Pichler, Simonds, Sowards & Pottlacher 2020 (NIST SRM 1155a, AISI 316L, DSC), Table 7 (CC BY 4.0) | 473–1253 K, 40점 | Kim 1975, ANL-75-55, Eq. (7) (옛 자료에 맞춘 추정값, 열화학 칼로리): 893 K에서 3.47 %, *wide* (독립) | ±2.1 % (인쇄된 k = 2 값을 그 점에 대한 비율로 본 최댓값) |
| `inconel_718_vs_temperature` | c_p | Agazhanov, Samoshkin & Kozlovskii 2019, Eq. (1), 인쇄된 식 (봉재, 열처리 밝히지 않음; DSC) (CC BY 3.0) | 300–500 K (밝힌 범위 298–800 K) | Pawel & Williams 1985, ORNL/TM-9616, Table 5 (시효 상태), 300·400·500 K에서 비교: 300 K에서 2.43 % (독립) | 2–3 % (3 % 표시) |
| `inconel_718_vs_temperature` | k | 같은 논문 Eq. (9), 저자들이 측정한 열확산율·c_p·밀도에서 계산 | 300–500 K (밝힌 범위 298–800 K) | 같은 표, 300·400·500 K: 400 K에서 9.12 % (독립) | 3–5 % (차이 표시) |
| `inconel_718_vs_temperature` | 밀도 | Pawel & Williams 1985, Table 5: 293 K에서 8.24 Mg/m³ (시효 상태), 밝힌 온도의 값 | 293 K만 | Agazhanov 등 2019: 밝히지 않은 상온에서 8.17 ± 0.08 g/cm³: 0.85 % (온도가 다르며 보정하지 않음) | 밝히지 않음 (차이 표시) |

Kim은 Type 316과 316L에 같은 값을 권하므로, 이 표는 그 차이 범위 안에서 316에도 해당합니다. Kim의 값은
추정값입니다. 옛 측정에 최소제곱으로 맞추고 녹는 범위까지 외삽한 것입니다.

Inconel 718의 c_p와 k 식은 298–800 K로 밝혀져 있지만 두 번째 출처는 300·400·500 K만 인쇄하므로, 표는
300–500 K로 넣습니다. 298–300 K와 500–800 K는 한 출처에만 기대므로 `not_entered`에 두며, 그 온도는 거부합니다
(`OutOfRange`). 식은 저온 상만 다룹니다. 논문은 가열할 때 상변태가 760 K에서 시작하고 첫 DSC 봉우리가
823.15 K라고 밝히며, 식은 800 K에서 끝납니다. 두 번째 출처는 시효 상태이고, 시효 재료가 열을 약 2 % 더 잘
전도한다고 적습니다. k 차이 9.12 %는 등급 허용 오차(10 %)에 가깝고, 세 온도 모두에서 두 번째 출처가 더 높습니다.
이 레코드로 하는 과도 열 해석은 300–500 K를 다룹니다. galerkin의 과도 열 풀이는 k(T)를 그 범위의
`ThermalConductivityModel`로 받고, 범위 밖의 초기 온도나 고정 온도는 거부합니다. 부피 열용량은 상수로 받으므로
ρ c_p는 고른 한 온도의 값으로 들어갑니다(밀도는 293 K 상수). simcase의 과도 열 종류는 라이브러리 재료 전체를 읽지 않습니다. 로컬 기록이 물성 하나로 이 기록을 부르면
이름으로 거부합니다. k가 식이라 표로 샘플링하지 않기 때문입니다.

**등록했으나 넣지 않음.** 각 항목의 수치는 데이터 파일의 `not_entered`에 남깁니다.

- 316L 열팽창, 500–1675 K: Pichler의 밀도 맞춤식(펄스 가열에서 선의 길이가 고정되므로 D₀/D가 부피비)과 Kim의
  Eq. (24)를 비교했습니다. 차이는 500 K에서 20.96 %, 1650 K에서 0.37 %로 줄며, 1100 K 아래에서는 등급 허용
  오차의 두 배(10 %)를 넘습니다.
- 316L 열전도율, 304L의 c_p·k·α(Kim, 300–1700 K): 독립 두 번째 출처가 없습니다.
- 304·316의 300 K 위 E(T): 자유롭게 다시 쓸 수 있는 인쇄 출처를 찾지 못했습니다.
- 304, 316, 5083, 6061-T6, Ti-6Al-4V, 무산소동, Inconel 718, Invar의 4–300 K 자료 전부(NIST 극저온 물성
  페이지, 맞춤식은 그대로 보관): 찾은 두 번째 출처(NBS Monograph 29, NIST Monograph 177, *LNG Materials and
  Fluids*, Battelle 초전도 기계 핸드북, TPRC)가 모두 그 페이지 자신의 참고문헌에 있습니다.
- 탄소강, 알루미늄 5083·6061, Ti-6Al-4V, Invar, 구리의 300 K 위: 미국 정부나 자유 라이선스 출처의 인쇄된 표가
  없습니다. 제조사 자료집은 쓰지 않습니다.
- Inconel 718의 298–300 K와 500–800 K c_p·k: 출처가 하나입니다(Agazhanov 등 2019). 두 번째 출처는 300–500 K를
  다룹니다.
- Inconel 718 열팽창: 두 번째 출처는 세 온도의 변형률(% 팽창)을 인쇄하며 α는 인쇄하지 않습니다. 그 표에서 얻은
  α는 표의 미분일 뿐입니다. 고온 상(Agazhanov 등 Eqs. (3), (5), (10), 1070–1473 K)에는 두 번째 출처가 없습니다.
- Inconel 718, Ti-6Al-4V, 316L의 E(T): 자유 라이선스 출처가 각각 하나뿐입니다(Rehmer 등 2023, Sci. Data, CC BY
  4.0, 자료 통합문서). 독립 두 번째 출처를 찾지 못했습니다.
- Tuli, Dutta & Mukherjee 2026 (CC BY 4.0)의 304 c_p와 k: 모델 출력에 맞춘 식이며, 식의 형태가 그림으로만
  인쇄되어 있고 Kim과의 독립성을 판단할 수 없습니다.
- Ti-6Al-4V(자유 라이선스 논문은 적층 제조 재료), 6061, 탄소강, 구리의 E와 α: 규칙에 맞는 쌍이 없습니다.

출처가 스스로 인쇄한 값과 대조한 검사 둘은 등록했으나 미충족입니다. 둘 다 입력된 값은 바꾸지 않습니다. Kim의 Eq. (24)는
14개 온도 중 12개에서 그의 Table 7을 인쇄된 마지막 자리의 절반 안으로 재현합니다(800 K에서 0.561자리, 1200 K에서
0.500자리 벗어남; Table 7은 밀도에서 계산했고 Eq. (24)는 그 표에 맞춘 식). Pichler의 Table 6 V/V0은 D₀/D와
5×10⁻⁴ 안에서 같지 않습니다(1000 K에서 최대 1.44×10⁻³; 그 열은 100 K마다 0.008씩 선형으로 증가).

이용 조건. Pichler 등: NIST의 공식 기여로 미국에서 저작권 보호를 받지 않으며 CC BY 4.0. ANL-75-55: 저작권을
주장하지 않는 계약자 보고서. NIST 극저온 페이지는 표준 참조 데이터(SRD)가 아니며, NIST의 비SRD 데이터
고지(17 U.S.C. §105)를 수치와 함께 보관합니다. Agazhanov 등: CC BY 3.0 (저자, 제목, 학술지 서지, DOI 표시).
ORNL/TM-9616: 저작권을 주장하지 않는 미국 에너지부 계약 연구소의 보고서.

### 그 밖의 금속

`metal_tables.json`은 원소 레코드 다섯을 더하고 위의 레코드에 물성을 덧붙이며, 같은 적재기가 읽습니다. 새 레코드는 합금
다음에 나열합니다. 덧붙임은 기존 레코드에 물성을 더할 뿐 바꾸지 않습니다. 표는 비교한 온도 구간만, 한 고체상 안에서만
넣습니다(철은 퀴리점 아래). M등급 허용 오차는 비열 3 %, 열팽창 5 %입니다.

| 이름 | 물성 | 출처 | 범위 | 두 번째 출처, 최대 차이 | 밝힌 불확도 |
|---|---|---|---|---|---|
| `iron_vs_temperature` | c_p (알파상) | Desai 1986, Table 2 | 298.15–1000 K, 18점 | NIST-JANAF Fe(cr): 500 K에서 0.21 % (일부 종속) | ±2 % |
| `molybdenum_vs_temperature` | c_p | Desai 1987, Table 14 | 298.15–2800 K, 34점 | NIST-JANAF Mo(cr): 1900 K에서 0.98 % (일부 종속) | ±2 % |
| `magnesium_vs_temperature` | c_p | NASA/TP-3287/REV1 (2001), Table III.28 | 298.15–900 K, 10점 | NIST-JANAF Mg(cr): 298.15 K에서 0.38 % (일부 종속) | 밝히지 않음 (3 % 표시) |
| `lead_vs_temperature` | c_p | 같은 보고서, Table III.38 | 298.15–600 K, 8점 | NIST-JANAF Pb(cr): 600 K에서 1.12 % (일부 종속) | 밝히지 않음 (3 % 표시) |
| `zinc_vs_temperature` | c_p | 같은 보고서, Table III.51 | 298.15–600 K, 5점 | NIST-JANAF Zn(cr): 600 K에서 0.79 % (일부 종속) | 밝히지 않음 (3 % 표시) |
| `aluminum_vs_temperature` (덧붙임) | c_p | 같은 보고서, Table III.2 | 298.15–900 K, 8점 | NIST-JANAF Al(cr): 900 K에서 2.75 % (일부 종속) | 밝히지 않음 (3 % 표시) |
| `copper_vs_temperature` (덧붙임) | α | NIST SRM 736 인증서 (1990) | 293–560 K, 15점 | Hidnert 1922, 열간 압연 전해동의 길이 식, 16–300 °C: 560 K에서 1.76 % (독립) | ±0.03×10⁻⁶ 1/K |
| `tungsten_vs_temperature` (덧붙임) | α | NBS SRM 737 인증서 (1976) | 180–750 K, 17점 | Hidnert & Sweeney 1925, 길이 식, −105–502 °C: 180 K에서 4.96 % (독립) | ±0.03×10⁻⁶ 1/K |

"일부 종속"은 두 기관이 일부 같은 측정을 각자 평가했고 어느 쪽도 상대의 값을 가져오지 않았다는 뜻입니다. 위의 구조용
합금은 더 엄격하게 읽습니다. 거기서는 1차 출처의 참고문헌에 있기만 해도 두 번째 출처로 치지 않습니다. 철의 경우
Desai는 400 K 위 JANAF 값의 바탕인 Hultgren 편찬의 공저자이기도 합니다. 모든 쌍은 차이를 계산하기 전에
등록했습니다. 몰리브덴의 1900 K 인쇄값은 이웃 값을 잇는 매끄러운 곡선보다 낮고, 표 자신의 엔탈피로 보아 오식일 수
있으나 인쇄된 대로 둡니다.

α의 두 번째 출처는 길이 L = L₀ (1 + a t + b t²)를 인쇄합니다(t는 °C). 정확한 규칙 `alpha_from_length_polynomial`이
α = a + 2 b t를 줍니다. 기준 길이가 다른 것(0 °C와 293 K)은 α를 0.05 %보다 적게 바꾸며 보정하지 않습니다. 인증서의 범위는 더
넓지만(구리 20–800 K, 텅스텐 80–1800 K) 위 범위 밖은 출처가 하나뿐이라 넣지 않습니다. 모든 레코드와 마찬가지로 차이는
두 값의 평균으로 나눈 값입니다. 텅스텐의 180 K 차이 4.96 %는 허용 오차 5 %에 가깝고, 1차 값으로 나누면 5.09 %로 허용 오차를
조금 넘습니다.

**등록했으나 넣지 않음.** 각 항목은 이유를 `not_entered`에 남깁니다.

- 티타늄 c_p(알파상), 298.15–1100 K: NASA/TP-3287/REV1 Table III.46과 NIST-JANAF의 비교는 등록했으나 미충족입니다. 최대
  차이는 1100 K에서 13.29 %로 등급 허용 오차의 두 배(6 %)를 넘습니다. 800 K에서는 3.28 %, 나머지 여덟 온도에서는 1.91 %
  이하입니다. 비교한 뒤에 등록한 범위를 줄이지 않습니다.
- 철 열전도율: 등록했으나 미충족입니다. 두 번째 출처의 식(Hust & Lankford 1984)은 비교 전에 그 보고서 자신의 Table 4.4.1을
  30점에서 0.5 W/(m K) 안으로 재현해야 했고, 한 점이 벗어났습니다(RRR 100, 300 K에서 79에 대해 78.48). Ho, Powell &
  Liley와의 쌍은 비교하지 않았습니다.
- 철 전기전도도: Hust & Lankford의 식과 비교할, 복제 조건이 분명한 출처가 없습니다.
- 산화마그네슘과 산화알루미늄 c_p: USGS Bulletin 2131과 NIST-JANAF가 같은 측정에 기댑니다.

이용 조건. SRM 인증서와 표준국 논문은 미국 정부 저작물입니다(17 U.S.C. 105). NASA/TP-3287/REV1: NASA 기술 보고서 서버가 공공 이용 허용으로 표시합니다. Desai의 논문(*J. Phys. Chem. Ref.
Data* **15**, 967과 **16**, 91; © 미국 상무장관, 미국물리학회와 미국화학회에 양도)은 다른 표처럼 쪽과 표를 밝혀 고른
행의 한 열만 인용합니다. NIST-JANAF는 두 출처가 함께 인쇄한 온도의 비교값으로만 나옵니다.

### 1 atm 유체

`fluid_tables.json`에는 1 atm의 공기와 액체 물이 있고, 같은 적재기가 읽어 맨 끝에 나열합니다. 각 물성은
출처가 인쇄한 점이며(점 사이 선형, 점 밖은 거부), 두 출처가 함께 인쇄한 온도에서 비교한 독립 두 번째 출처가 있어야
들어갑니다. 물성 하나에 두 번째 출처가 여럿일 수 있고 각각 같은 규칙으로 판정합니다. 두 번째 출처는 밝힌 온도의 인쇄된
점 하나일 수도 있으며, 그 온도에서만 비교합니다. 키 `dynamic_viscosity`(Pa s)는 새것이고, R등급 허용 오차 2 %를 그
파일에 저장합니다. 그 밖의 R등급 허용 오차는 밀도 0.5 %, 열전도율 2 %, 비열 1 %입니다. 이 표를 자동으로 읽는 곳은
없습니다. 유동 엔진은 상수 물성을 받습니다(아래 예). 293.15 K 상수 `dry_air`와 `liquid_water`는 바뀌지 않습니다.

| 이름 | 물성 | 출처 | 범위 | 두 번째 출처, 최대 차이 | 밝힌 불확도 |
|---|---|---|---|---|---|
| `dry_air_vs_temperature` | 밀도 | NBS Circular 564 (Hilsenrath 등 1955), Table 2-2, 1 atm | 200–1000 K (800 K까지 10 K, 그 위 50 K) | NASA TP-1906 (Gordon 1982) Table 1A, NASA 몰질량의 이상 기체 식: 200 K에서 0.23 % | 밝히지 않음 (0.5 % 표시) |
| `dry_air_vs_temperature` | c_p | Circular 564, Table 2-3, 1 atm | 200–1000 K | TP-1906 (JANAF 1977 이상 기체): 310 K에서 0.16 % | 밝히지 않음 (1 % 표시) |
| `dry_air_vs_temperature` | 점도 | Circular 564, Table 2-8 | 200–1000 K | TP-1906 (Hanley & Ely 1973, 혼합 규칙): 1000 K에서 3.02 %, *wide* | "2 퍼센트 이내" (차이 표시) |
| `liquid_water_vs_temperature` | 밀도 | Thiesen 1904, NBS Circular 19 (1924), Table 31 | 273.15–314.15 K | Chappuis 1907, 같은 Circular, Table 32: 0.001 % | 밝히지 않음 (0.5 % 표시) |
| `liquid_water_vs_temperature` | 점도 | Bingham & Jackson 1918, Table 6 (1 °C 간격) | 278.15–368.15 K | Hardy & Cottington 1949: 95 °C에서 0.30 % (독립이 아닐 수 있음: 척도를 비교하지 않는 20 °C의 Bingham & Jackson 값 1.0050 cP에 맞춤); Swindells, Coe & Godfrey 1952, 20 °C 절대 측정: 0.31 % | 밝히지 않음 (2 % 표시) |
| `liquid_water_vs_temperature` | c_p | Osborne, Stimson & Ginnings 1939, Table 6 | 278.15–368.15 K | Barnes 1909 (같은 논문 Table 9에 실린 값): 95 °C에서 0.28 % | 밝히지 않음 (1 % 표시) |
| `liquid_water_vs_temperature` | 정적 비유전율 | Malmberg & Maryott 1956, J. Res. NBS 56, Table 2 (5 °C 간격) | 283.15–363.15 K | Fernández 등의 브리지 측정, JPCRD 24, 33 (1995)에 실린 값: 온도 열 곳에서 비교, 10 °C에서 0.20 % | ±0.05 (0.09 %; 차이를 표시) |

공기 밀도의 두 번째 출처는 NASA 몰질량(28.9651 g/mol)의 이상 기체 식이므로, 이 쌍은 Circular 564의 몰질량과 1 atm의
작은 비이상성만 확인합니다. 공기 c_p는 이상 기체 값과 비교하며, 1 atm의 실제 기체 부분은 보정하지 않습니다. 온도는
출처 자신의 척도(수소 척도, ITS-27, IPTS-48)이며 ITS-90으로 바꾸지 않습니다. 물 밀도는 1901년 리터의 그램/밀리리터
(1 ml = 1.000028 cm³)이며 정확히 변환합니다.

물의 비유전율은 `dielectric_tables.json`에 있습니다. 이 파일은 물 레코드에 `relative_permittivity`를 더하며, R등급 허용
오차는 0.5 %입니다. 이 값은 **정적** 값입니다. 손실은 주지 않으며, 물의 유전율이 떨어지고 손실이 커지는 마이크로파
주파수에서는 성립하지 않습니다. 출처에는 0–5 °C와 95–100 °C도 있지만, 두 번째 출처에 짝이 없거나 출처에 측정이 없어
넣지 않았습니다. 허용 오차를 등록하기 전에 두 출처의 값을 이미 보았습니다. 두 출처의 온도는 ITS-90에서 0.005 K 안으로
짝지었습니다. 1956년 논문 본문의 식에는 오식이 있어(초록에는 0.40008, 본문에는 0.4008) 식이 아니라 표를 저장합니다.
이 표를 읽는 시뮬레이션 문서는 없습니다. 표를 계산해 그 수를 넣으십시오.

```python
water = physmat.material("liquid_water_vs_temperature").properties
float(water["relative_permittivity"](temperature=298.15))     # 78.304
water["relative_permittivity"](temperature=373.15)            # OutOfRange: 표는 363.15 K에서 끝남
```

**등록했으나 넣지 않음.** 각 항목은 이유와, 있으면 수치를 `not_entered`에 남깁니다.

- 공기 열전도율, 200–600 K: Circular 564 Table 2-9와 TP-1906의 비교는 등록했으나 미충족입니다. 최대 차이는 500 K에서
  4.85 %이고, 400–600 K에서 등급 허용 오차의 두 배(4 %)를 넘습니다. Circular 564는 열전도율을 "4 퍼센트 이내"로 밝힙니다.
- 물 열전도율: 규칙에 맞는 쌍이 없습니다(NSRDS 총서의 1966년 계약자 편찬물 NSRDS-NBS 8은 쓰지 않고, Jakob 1920은
  받지 못했습니다).
- 41 °C 위의 물 밀도: 출처가 하나(Thiesen)입니다. 1939년 증기표 값은 같은 자료를 다시 맞춘 것입니다.
- MIL-PRF-23699 터빈 오일과 글리콜-물: 쓸 수 있는 쌍이 없습니다(쓸 수 있는 물성이 하나이거나, 자유 출처가 하나).

출처를 그 자신의 식과 대조한 검사 넷은 등록했으나 미충족입니다. 입력된 값은 바뀌지 않습니다. Circular 564의 점도 식은
입력한 65개 온도 중 20개에서 표와 인쇄된 마지막 자리의 절반보다 더 벗어나고(780 K에서 최대 1.3자리), 열전도율 식은
41개 중 6개에서 벗어납니다(230 K에서 최대 0.87자리). Bingham & Jackson의 Eq. (10)은 그들이 인쇄한 형태로 입력한 91점 중
42점에서 Table 6과 다르고(6 °C에서 최대 4.8자리, 0.03 %), Osborne 등의 식은 91점 중 3점에서 Table 6과 다릅니다(0.51자리).

이용 조건. 직원이 쓴 NBS·NIST 간행물은 미국에서 저작권 보호를 받지 않으며, NIST는 기술 총서의 재인쇄를 허락합니다.
Circular 19 (1924)와 1918년 Bulletin은 연도로도 미국 공유 저작물입니다. NASA TP-1906: NASA의 저작권 판정은 "공공 이용
허용"입니다. NIST 표준 참조 데이터(Chemistry WebBook)는 저작권이 있어 여기서 쓰지 않습니다.

예: 엔진은 상수를 받으므로, 막 온도에서 표를 계산해 그 수를 넘깁니다. 공기와 물의 열전도율은 넣지 않았으니 직접
출처를 두고 주십시오.

```python
import physmat

air = physmat.material("dry_air_vs_temperature").properties
T_film = 0.5 * (400.0 + 300.0)                                   # 벽과 자유 흐름, K
mu = float(air["dynamic_viscosity"](temperature=T_film))         # Pa s
rho = float(air["density"](temperature=T_film))                  # kg/m^3
cp = float(air["specific_heat"](temperature=T_film))             # J/(kg K)

# flow2d (flow.navier_stokes2d): 상수로 된 문서 재료
materials = {"air": {"dynamic_viscosity": f"{mu!r} Pa s", "mass_density": f"{rho!r} kg/m^3",
                     "source": "physmat dry_air_vs_temperature at 350 K"}}

# 복합 열전달 (galerkin.conjugate_heat.solve_conjugate_heat): 영역별 rho c_p
volumetric_heat_capacity = {"fluid": rho * cp, "solid": 0.0}

water = physmat.material("liquid_water_vs_temperature").properties
water["density"](temperature=320.0)     # OutOfRange: 물 밀도 표는 314.15 K에서 끝남
```

## 비선형 재료 데이터 (출처 있음, 출처 범위 밖은 거부)

`physmat.nonlinear_names()`는 물성이 비선형 재료 데이터인 레코드를 나열합니다: 무방향성 전기강판의 자화
곡선 16개(`electrical_steel_<등급>`, 물성 `magnetization_curve`)와 Treloar 천연고무의 Ogden 상수
(`natural_rubber_treloar_1944`, 물성 `hyperelastic_ogden`). 이름이 새것이라 다른 레코드는 바뀌지 않습니다.
`physmat.material`이 정확한 이름으로 찾습니다. 각 물성의 `value`는 온도의 함수가 아니라 객체
(`physmat.MagnetizationCurve`, `physmat.OgdenConstants`)이고, 출처의 조건(`condition`)에서 성립합니다.

```python
curve = physmat.material("electrical_steel_m270_35a").properties["magnetization_curve"]
c = curve.value
c.points                                  # [(2500.0, 1.6031...), (5000.0, 1.6963...), (10000.0, 1.8126...)]: (H A/m, B T)
c.flux_density(magnetic_field=4000.0)     # 점 사이에서 H에 선형
c.field_strength(magnetic_flux_density=1.65)   # 정확한 역함수, B에 선형
c.flux_density(magnetic_field=1000.0)     # OutOfRange: 첫 점보다 아래; 외삽하지 않음
curve.cross_check, curve.relative_uncertainty

rubber = physmat.material("natural_rubber_treloar_1944").properties["hyperelastic_ogden"].value
rubber.moduli, rubber.exponents           # mu_p (Pa), alpha_p
rubber.shear_modulus                      # sum(mu_p alpha_p) / 2 = 414 kPa
rubber.uniaxial_nominal_stress(stretch=2.0)    # 비압축, Pa; 늘림비 1–7.6 밖은 거부
```

- **자화 곡선.** 출처는 50 Hz에서 첨두 자기장 세기 2500, 5000, 10000 A/m의 전형적인 첨두 자기 분극 J를
  인쇄합니다. physmat은 B = J + mu0 H를 인쇄된 십진수에서 정확히 계산해 한 번만 반올림해 저장합니다
  (`polarization`은 J를 그대로 둠). `flux_density`는 점 사이에서 H에 선형이고 `field_strength`는 그 정확한
  역함수입니다. 2500 A/m 아래와 10000 A/m 위에서는 둘 다 `physmat.OutOfRange`를 냅니다. 곡선의 무릎과
  저자장 부분은 출처의 표에 **없어서** 넣지 않았습니다. 이 값은 DC 정규 곡선이 아니라 AC(50 Hz) 전형값이고,
  자료표는 시험 방법과 방향을 다시 밝히지 않습니다.
- **Ogden 상수.** Treloar(1944)의 세 시험 모두에 맞춘 Ogden(1972)의 3항 상수로, kg cm⁻²(킬로그램힘;
  Pa로는 × 98066.5, 정확)로 인쇄되어 있습니다. `uniaxial_nominal_stress`는 비압축 단축 공칭응력이고, 늘림비
  1–7.6 밖은 거부합니다(Treloar 단축 데이터의 범위; 두 적합 논문 모두 범위를 인쇄하지 않음). 역사적인 한
  배합이지 일반 고무가 아닙니다.
- **레코드가 들어가는 기준.** 상수·온도 표와 같습니다. 독립 두 번째 출처를 비교 전에 정한 점에서 이 파일의
  등급 허용오차로 비교합니다(B: 같은 자기장 세기에서 자속 밀도 10 %; H: 늘림비 1.25, 1.5, …, 공통 범위까지의
  비압축 단축 공칭응력 10 %). 허용오차 안이면 들어가고, 두 배까지는 `cross_check`에 *넓음* 표시를 달고
  들어가며, 그보다 크거나 독립 두 번째 출처가 없으면 들어가지 않고 데이터 파일의 `not_entered`에 수치를
  남깁니다. `relative_uncertainty`는 가장 큰 차이입니다.

| 이름 | 1차 출처 J, 2500·5000·10000 A/m (T) | 두 번째 출처 | 가장 큰 차이 |
|---|---|---|---|
| `electrical_steel_m270_35a` | 1.60, 1.69, 1.80 | 1.54, 1.65, 1.77 | 3.81 % (2500 A/m에서) |
| `electrical_steel_m300_35a` | 1.53, 1.62, 1.74 | 1.55, 1.65, 1.78 | 2.26 % (10000 A/m에서) |
| `electrical_steel_m330_35a` | 1.56, 1.65, 1.77 | 1.56, 1.66, 1.78 | 0.60 % (5000 A/m에서) |
| `electrical_steel_m310_50a` | 1.53, 1.62, 1.74 | 1.57, 1.66, 1.79 | 2.81 % (10000 A/m에서) |
| `electrical_steel_m330_50a` | 1.53, 1.62, 1.74 | 1.58, 1.67, 1.79 | 3.21 % (2500 A/m에서) |
| `electrical_steel_m350_50a` | 1.58, 1.67, 1.78 | 1.58, 1.67, 1.79 | 0.56 % (10000 A/m에서) |
| `electrical_steel_m400_50a` | 1.59, 1.67, 1.79 | 1.58, 1.67, 1.79 | 0.63 % (2500 A/m에서) |
| `electrical_steel_m470_50a` | 1.59, 1.67, 1.79 | 1.58, 1.67, 1.79 | 0.63 % (2500 A/m에서) |
| `electrical_steel_m530_50a` | 1.61, 1.70, 1.81 | 1.59, 1.68, 1.80 | 1.25 % (2500 A/m에서) |
| `electrical_steel_m600_50a` | 1.63, 1.71, 1.82 | 1.63, 1.72, 1.83 | 0.58 % (5000 A/m에서) |
| `electrical_steel_m700_50a` | 1.62, 1.71, 1.82 | 1.64, 1.72, 1.84 | 1.22 % (2500 A/m에서) |
| `electrical_steel_m800_50a` | 1.63, 1.71, 1.82 | 1.65, 1.74, 1.85 | 1.73 % (5000 A/m에서) |
| `electrical_steel_m400_65a` | 1.57, 1.66, 1.78 | 1.58, 1.68, 1.79 | 1.19 % (5000 A/m에서) |
| `electrical_steel_m470_65a` | 1.60, 1.69, 1.80 | 1.59, 1.68, 1.80 | 0.63 % (2500 A/m에서) |
| `electrical_steel_m600_65a` | 1.62, 1.71, 1.82 | 1.60, 1.69, 1.80 | 1.24 % (2500 A/m에서) |
| `electrical_steel_m800_65a` | 1.64, 1.73, 1.84 | 1.65, 1.74, 1.85 | 0.61 % (2500 A/m에서) |

1차 출처: SIJ Acroni 기술 자료표 SIWATT M…-1/1-2023-EN의 전형값. 두 번째: Cogent Power(Surahammars Bruks
AB) *Electrical Steel Non Oriented Fully Processed*, "Typical magnetic properties at 50 Hz", p. 6. 같은
EN 10106 등급을 두 생산자가 측정한 값입니다.

`natural_rubber_treloar_1944`는 **넓음**으로 들어갔습니다: Twizell과 Ogden(1983, Table 1)이 표로 옮긴
Ogden(1972) 상수를 Connolly, Mackenzie, Comlekci(2017, Table 2, "Abq" 열)의 독립 적합과 비교했고, "Abq" 열은
Abaqus의 형식 W = Σ 2μᵢ/αᵢ² (…)로 읽었습니다(논문은 이 형식을 인쇄하지 않음). 26개 늘림비에서 가장 큰
차이는 늘림비 7.5에서 10.00 %입니다. 같은 논문의 다른 수렴 적합("H-J")은 4.43 %이고, 두 열을 다 비교한 뒤
더 보수적인 열을 골랐습니다. 두 적합 모두 같은 데이터에 맞춘 것이라, 이 일치는 상수가 Treloar의 데이터를
나타낸다는 뜻이지 두 번째 고무를 측정했다는 뜻이 아닙니다.

**galerkin에서 쓰기.** physmat은 galerkin을 가져오지 않으므로 사용자가 수치를 넘깁니다.

```python
import numpy as np
from galerkin.magnetostatics import BHCurve
from galerkin.hyperelasticity3d import Ogden

b, h = physmat.material("electrical_steel_m400_50a").properties["magnetization_curve"].value.bh_points()
steel = BHCurve(magnetic_flux_density=np.r_[0.0, b], magnetic_field=np.r_[0.0, h])

rubber = physmat.material("natural_rubber_treloar_1944").properties["hyperelastic_ogden"].value
model = Ogden(rubber.terms)            # youngs_modulus = 2 * rubber.shear_modulus * (1 + nu)와 함께
```

- `BHCurve`에는 출처가 주지 않는 원점이 필요합니다. (0, 0)에서 첫 점까지의 구간은 사용자의 선택입니다(여기서는
  직선, 비투자율 약 500). galerkin은 H(B)를 PCHIP로 보간하고 마지막 점 너머는 기울기 mu0로 잇는데, physmat은
  거기서 거부합니다. 따라서 2500 A/m 아래의 자기장은 가정한 곡선 위에서 풀립니다.
- galerkin의 `Ogden`은 압축성이고 전단 탄성률을 풀이기에 준 영률과 푸아송 비에서 얻습니다. 레코드는
  비압축이고 푸아송 비를 주지 않습니다. nu = 0.4999에서 늘림비 1.5의 균일 단축 단위 정육면체는 레코드의
  공칭응력과 0.004 % 안에서 맞습니다(시험 기준 1 %). galerkin은 늘림비 1–7.6 밖을 거부하지 않습니다.

**넣지 않은 것**(수치와 이유는 데이터 파일의 `not_entered`): EN 10106 등급의 전체 전형 곡선(한 생산자의 전체
표만 찾음), AK Steel M-19(유일하게 찾은 인쇄 표는 허가 없이 소프트웨어에 넣을 수 없음), 저탄소강과 순철
(공개 표 쌍 없음), Treloar의 Mooney–Rivlin 상수(찾은 두 적합이 인쇄된 대로 169 % 차이), 경도별 일반 고무
(한 배합의 출처 쌍 없음), 그리고 모든 소성 유동 곡선: OFHC 구리(Johnson & Cook 1983 대 Bonora 외 2015:
소성 변형률 0.02에서 약 119 %), 알루미늄 6061-T6(소성 변형률 범위를 밝힌 적합 없음), SAC305(공개된 상온
유동 곡선 두 개 없음; 발표된 Anand 상수 묶음이 한 자릿수 차이). 그래서 physmat에는 유동 곡선 종류가 없고,
`galerkin.plasticity3d`는 항복 응력과 경화 계수를 계속 직접 받습니다.

## 전기·유전 레코드 (출처 있음, 상온)

`physmat.electrical_names()`는 상온의 전기전도도 σ(S/m), 비유전율 ε_r, 손실 탄젠트 tan δ(무차원) 레코드를
나열합니다. 값마다 출처, 조건, `relative_uncertainty`, 독립된 교차 검증이 붙습니다. 이름이 `_electrical`로
끝나므로 `copper`, `copper_vs_temperature`와 다른 레코드의 값과 뜻은 그대로입니다.

```python
cu = physmat.material("copper_electrical")
s = cu.properties["electrical_conductivity"]
s.value, s.unit                  # 59594755.66150179 S/m: 1 / (1.678e-8 Ohm m), Matula 1979, 293 K
s.condition, s.cross_check       # 출처의 조건; WebElements, 상대 차이 2.47 %
physmat.material("tungsten_vs_temperature").property("electrical_conductivity", temperature=1500.0)
```

- **값이 들어가는 방식.** 열·기계 상수와 같습니다. 기본 출처와 독립된 두 번째 출처의 상대 차이
  |a − b| / 평균을, 값을 모으기 전에 정한 등급 허용오차와 비교합니다(σ: 금속 5 %, 솔더 10 %; ε_r: 세라믹·유리
  5 %, 고분자·적층판 10 %; tan δ: 50 %). 허용오차 안이면 들어가고, 두 배까지는 *wide*로 들어가며, 그 밖이면
  들어가지 않고 데이터 파일의 `not_entered`에 수치와 사유가 남습니다.
- **변환.** 비저항을 인쇄한 출처는 인쇄된 값과 정확한 배율로 저장하고, σ는
  `float(1 / (Fraction(printed) * Fraction(scale)))`로 한 번만 반올림합니다. %IACS로 인쇄된 전도도는
  100 %IACS = 58 MS/m를 정확히 씁니다. 저장된 값이 인쇄된 값의 변환이 아니면 불러오기가 거부합니다.
- **주파수.** ε_r와 tan δ는 두 출처가 같은 주파수(10 % 이내)를 밝힐 때만 비교합니다. 물성의 `condition`에
  주파수가 적혀 있습니다. 주파수를 밝히지 않은 출처는 쓰지 않고, 주파수가 다른 쌍은 불러오기가 거부합니다.
  "< x"로만 인쇄된 손실 탄젠트는 쓰지 않습니다.

| 이름 | σ (S/m) | 출처 | 두 번째 출처, 상대 차이 |
|---|---|---|---|
| `copper_electrical` | 5.959×10⁷ | Matula 1979, Table 2, 293 K | WebElements: 2.47 % |
| `aluminum_electrical` | 3.774×10⁷ | Desai, James & Ho 1984, Table 1, 293 K | WebElements: 1.87 % |
| `gold_electrical` | 4.517×10⁷ | Matula 1979, Table 5, 293 K | WebElements: 0.63 % |
| `silver_electrical` | 6.301×10⁷ | Matula 1979, Table 11, 293 K | WebElements: 2.67 % |
| `tungsten_electrical` | 1.894×10⁷ | Desai, Chu, James & Ho 1984, Table 5, 293 K | WebElements: 2.25 % |
| `molybdenum_electrical` | 1.873×10⁷ | Desai, Chu, James & Ho 1984, Table 3, 293 K | WebElements: 2.95 % |
| `brass_c26000_electrical` | 1.624×10⁷ | Copper Development Association, 20 °C에서 28 %IACS | Wieland M30, 16 MS/m: 1.49 % (독립이 아닐 수 있음) |
| `stainless_steel_304_electrical` | 1.395×10⁶ | Flynn, NBS Report 9869 (1968), AISI 304 시편 하나, 20 °C, ±0.5 % | Swiss Steel 1.4301 자료표, 20 °C: 1.80 % |
| `ti6al4v_electrical` | 5.848×10⁵ | NASA-CR-123775 재료 자료 핸드북(1972), 20 °C | Aerospace Specification Metals 자료표, 온도 밝히지 않음: 4.01 % (독립이 아닐 수 있음) |

WebElements는 값마다 출처를 밝히지 않으므로, 평가 자료와 같은 측정에 기댈 수 있습니다. 교차 검증 문구가 이를
밝힙니다.

**한계: 들어가지 않은 값.** 각 값은 `electrical.json`의 `not_entered`에 사유와 함께 남습니다.

- **출처 이용 약관이 복제를 제한함(쓰지 않음):** 96 % 알루미나·질화알루미늄·용융 실리카의 1 MHz ε_r. 각 값의
  출처 하나가 이용 약관으로 내용 복제를 제한합니다. 그런 출처의 수치는 physmat에 복사하지 않고, 다른 출처의 값만
  남깁니다. 스테인리스강 304와 Ti-6Al-4V는 그런 약관의 제조사 자료표 대신 NBS와 NASA 보고서를 썼습니다.
- **기본 평가 자료를 찾지 못함:** 니켈과 주석(웹 모음 자료만 있음).
- **차이가 허용오차의 두 배를 넘음:** SAC305 솔더, 두 제조사 자료표 사이 23.9 %, 기준 2 × 10 %.
- **손실 탄젠트:**
  - 96 % 알루미나와 질화알루미늄: 두 번째 출처가 "dielectric loss factor"를 인쇄하지만 tan δ인지
    ε_r tan δ인지 밝히지 않습니다.
  - 용융 실리카: 출처가 하나입니다.
- **패키지 고분자, 출처 하나 또는 주파수를 밝힌 출처 없음:** FR-4(Isola 370HR, 1 GHz), 폴리이미드 필름(DuPont
  Kapton HN, 1 kHz), 에폭시 몰드 컴파운드(Resonac CEL-9220HF10, 1 MHz), 솔더 마스크(Taiyo PSR-4000 D10ME,
  1 MHz), 언더필, PTFE(같은 기원의 사본 두 개).

주파수 의존성, ε_r·tan δ의 온도 의존성, 이방성, 반도체 전도도는 없습니다. simcase는 이 레코드를 읽지 않으며,
전자기 재료는 로컬 레코드에서 가져옵니다.

## 공기 (Ciddor 1996)

`vacuum`은 n = 1입니다. `standard_air`는 P. E. Ciddor, "Refractive index of air: new equations for the visible and near infrared", *Appl. Opt.* **35**, 1566–1573 (1996)의 습한 공기 모델로, 출판된 식에서 구현했습니다. 표준 건조 공기의 분산과 CO2 보정, 수증기의 분산, BIPM 1981/91 습공기 밀도(포화 수증기압, 증강 계수, 압축률 Z), 밀도비 혼합 규칙으로 이루어집니다.

```python
std = physmat.material("standard_air")                # 15 °C, 101325 Pa, 0 % RH, 450 ppm CO2
std.refractive_index(vacuum_wavelength=6.33e-7)       # 1.00027653
lab = physmat.ciddor_air(temperature=293.15, absolute_pressure=101325.0,
                         relative_humidity=0.5, co2_mole_fraction=450e-6)   # 20 °C; all four required
lab.refractive_index(vacuum_wavelength=6.33e-7)       # 1.00027137
lab.property("density", temperature=293.15)           # 1.19925 kg/m³, BIPM 1981/91 (temperature in K)
warm = physmat.ciddor_air(temperature=298.15, absolute_pressure=101325.0,
                          relative_humidity=0.5, co2_mole_fraction=450e-6)  # the same air at 25 °C
physmat.ciddor_air(temperature=293.15, absolute_pressure=101325.0, relative_humidity=None,
                   co2_mole_fraction=450e-6, vapor_pressure=1200.0)   # the water as its partial pressure in Pa
```


조건은 `temperature`(K), `absolute_pressure`(Pa), `relative_humidity`(분수; 또는 `relative_humidity=None`과 함께 수증기 분압 `vapor_pressure`, Pa), `co2_mole_fraction`(450e-6이 450 ppm)입니다. Ciddor 식은 °C와 ppm을 받으며, `ciddor_air`는 이를 십진 규칙 `Fraction(repr(T)) − 273.15`, `Fraction(repr(x)) · 10⁶`으로 구합니다. 그래서 233.15 K는 정확히 −40 °C이고(`233.15 − 273.15`이면 −39.99999999999997), `ciddor_air(temperature=288.15, ...)`는 `standard_air` 레코드와 비트 단위로 같습니다. 재료의 `datum_temperature`는 주어진 `temperature`입니다. Ciddor는 0.3–1.69 µm, 233.15–373.15 K(−40~+100 °C), 80–120 kPa, RH 0–100 %, CO2 몰분율 0–0.002(0–2000 ppm)에서 식을 제시하며, 실험실 조건에서 n의 불확도는 2–5e-8입니다(NIST 추정은 k = 2에서 약 2e-8, 극한 조건에서 최대 1e-7). 범위 밖 파장은 `OutOfRange`를 일으키고, 범위 밖 조건은 재료를 만들 때 `strict=False`가 아니면 예외를 일으킵니다(`strict=False`는 식을 외삽합니다). 밀도 `Property`는 재료의 압력·습도·CO2에서 켈빈 온도의 함수로 BIPM 식을 계산합니다. 233.15–373.15 K 밖에서는 `OutOfRange`를 일으키며, `strict=False`로 만든 재료에서만 외삽합니다. 습도 모델은 Ciddor가 쓴 Davis(1992)의 물 위 포화 수증기압을 사용합니다. 0 °C 아래에서 NIST는 얼음 위 식을 따로 쓰므로 영하의 습한 공기는 1e-9 수준에서 다릅니다.

## 금속 열전도율의 온도 의존성 (Hust & Lankford 1984)

Cu와 Al의 `thermal_conductivity` 속성과 Cu, Al, W용 `physmat.metal_thermal_conductivity`는 J. G. Hust, A. B. Lankford, *Thermal conductivity of aluminum, copper, iron, and tungsten for temperatures from 1 K to the melting point*, NBSIR 84-3007, National Bureau of Standards (1984), [doi:10.6028/NBS.IR.84-3007](https://doi.org/10.6028/NBS.IR.84-3007)의 식을 계산합니다. 금속마다 식 하나이며, 순도 매개변수는 잔류저항비 RRR = ρ(273 K)/ρ(0 K)입니다(보고서 식 1.1.3–1.1.6, 1.2.2; T는 K, λ는 W/(m K)).

```
λ    = 1 / (W0 + Wi + Wi0)
W0   = β / T,            β = ρ0 / L0,   ρ0 = ρi,273 / (RRR − 1),   L0 = 2.443e-8 V²/K²
Wi   = P1 T^P2 / (1 + P1 P3 T^(P2+P4) exp(−(P5/T)^P6)) + Wc(T)
Wi0  = P7 Wi W0 / (Wi + W0)
```

W0는 전자–결함(잔류) 열저항, Wi는 고유 전자–포논 열저항, Wi0는 둘의 상호작용 항, Wc는 작은 경험적 보정입니다. 매개변수 P1–P7과 Wc는 보고서의 값(2.1, 3.1, 5.1절; 구리는 P7 = 0.838/βr^0.1661, βr = β/0.0003)이고, ρi,273은 Cu, Al, W에 대해 15.4, 24.8, 48.4 nΩ m입니다(1.5절). 보고서의 표는 저장하지 않습니다.

```python
cu = physmat.material("Cu")
cu.property("thermal_conductivity", temperature=np.array([4.0, 20.0, 77.0, 300.0]))   # 628, 2420, 544, 397 (RRR 100)
physmat.metal_thermal_conductivity("Cu", temperature=20.0, residual_resistivity_ratio=300.0)   # 5073: purer copper
physmat.metal_thermal_conductivity("W", temperature=300.0, residual_resistivity_ratio=100.0)   # 175.6
physmat.MINIMUM_TEMPERATURE                                         # 1.0 K: the validity starts at 1 K
```

- **라이브러리의 RRR 100**(Cu와 Al): 보고서 자체 표의 열이고, NIST 극저온 적합식의 OFHC 구리 등급이며(Hust & Lankford는 상용 구리선을 RRR 50–500으로 봄), 대체한 편람 300 K 상수와 2 % 이내입니다(Cu 397 대 401, Al 234 대 237, W 176 대 174 W/(m K)). `metal_thermal_conductivity`는 순도를 `residual_resistivity_ratio`(필수)로 받습니다. 약 100 K 아래에서는 값이 순도에 크게 좌우됩니다(Cu 20 K: RRR 30, 100, 300에서 843, 2408, 5054 W/(m K)). 금속 이름은 정확히 `"Cu"`, `"Al"`, `"W"`입니다.
- **유효 범위**: `MINIMUM_TEMPERATURE`(1 K)부터 녹는점까지(Cu 1357.77 K, Al 933.47 K, W 3695 K), 어닐링한 벌크 시편. 보고서는 1차 데이터를 약 ±15 %(Cu; 어닐링하지 않은 시편은 20 %), RRR 경향 없는 무작위 편차(Al), ±7 %(W)로 표현하며, 구리 적합식은 RRR 20 아래에서 점차 타당성을 잃는다고 적습니다. 범위 밖 온도는 `strict=False`가 아니면 `OutOfRange`를 일으킵니다. RRR은 1보다 커야 하고(`ValueError`), 적합 데이터의 RRR 범위(Cu 20–1800, Al 13–16800, W 30–170) 밖이면 `strict=False`가 아닌 한 `OutOfRange`를 일으킵니다(`strict=False`는 외삽; 보고서 자체 표는 RRR 3000, 10000, 300까지 있음).
- **검증**(`tests/physmat/test_conductivity_temperature.py`, 사전 등록 기준): 보고서의 표 2.4.1(Cu)과 3.4.1(Al)을 1.5 % 이내로 재현합니다(Al의 한 항목, RRR 100의 700 K 값 229 W/(m K)는 더 순수한 열보다 큰 오식이라 제외). Cu RRR 100은 NIST Cryogenic Material Properties의 OFHC 적합식(RRR 100; 데이터는 NIST Monograph 177)과 4, 20, 77, 150, 300 K에서 2.3 % 이내(RRR 50과 300은 3.0 %와 0.6 %), Ho, Powell & Liley(1972) 권장값과 100–1300 K에서 4.3 % 이내로 일치합니다. Al과 W는 Ho, Powell & Liley와 각각 3.8 %(150–900 K), 4.0 %(100–3000 K) 이내이고, 그 시편의 순도에서 100 K 값은 2 % 이내입니다. 텅스텐은 보고서에 인쇄된 매개변수가 표 5.4.1을 2 % 이내로 재현하지만, 더 순수한 열의 열전도율 최대값 부근에서는 표가 식보다 최대 3.5 %(RRR 100, 14–50 K), 7.2 %(RRR 300, 9–50 K) 높습니다. 매개변수는 스캔을 고해상도로 다시 읽어 인쇄된 그대로임을 확인했으므로 이는 원전 자체의 불일치이며, 기록만 하고 고치지 않았습니다. Cu와 W는 최대값이 하나이고(RRR 100에서 22 K, 2447과 786 W/(m K)) 300 K까지 단조 감소합니다. Al(24 K, 1630 W/(m K))은 242 K 부근의 얕은 최소값까지 감소한 뒤 300 K까지 0.5 % 오르며, 보고서 표와 Ho, Powell & Liley도 같습니다.
- **출처**: 보고서는 미국 정부 저작물로 미국 안에서는 저작권 대상이 아닙니다(17 U.S.C. 105). 미국 밖에서의 지위는 그 법률이 정하지 않으므로 패키지 `NOTICE`와 [제3자 소프트웨어](../../third-party.md#데이터와-출판-수치)에 사실만 적고 판단하지 않습니다. 텅스텐은 아직 내장 재료가 아니므로(광학 모델이 없음) `physmat.metal_thermal_conductivity("W", ...)`를 사용하세요.

## 광학 모델

`physmat.constant_model(refractive_index=...)`와 `physmat.sellmeier_model(strength=..., resonance_wavelength_squared=... 또는 resonance_wavelength=..., constant=1.0, valid_vacuum_wavelength=None)`는 문서의 `refractive_index`가 받는 두 형식을 SI 값으로 만듭니다. n + i k(허수부 `-0.0`은 그대로 유지), 그리고 n² = constant + Σ strengthᵢ λ²/(λ² − Cᵢ)로, Cᵢ는 m² 또는 공명 파장(m)으로 주고 유효 범위는 m로 줍니다(아래가 열리면 `(None, high)`). `physmat.Material(name, model)`로 감싸 씁니다. 계수는 십진 규칙으로 모델의 제곱 마이크로미터로 바꾸므로, µm²로 17자리까지 쓴 계수는 마이크로미터 double과 마지막 비트가 다를 수 있습니다(측정: n에서 상대 1.5e-16).

라이브러리의 모델은 `physmat.kernels`의 내부 커널 `Constant`, `Sellmeier`, `Tabulated`(선형 보간), `Composite`(한 모델에서 n, 다른 모델에서 k), `Drude`, `DrudeLorentz`(Rakić 형식, 에너지는 eV), `RIIFormula`(refractiveindex.info의 아홉 분산식을 저장된 그대로), `CiddorAir`입니다. 이들은 `index`, `n`, `k`, `eps`, `group_index`에서 마이크로미터를 받습니다. 재료의 `optical`과 `physmat.rii` 레코드의 `dispersion`이 이런 모델입니다.

## 데이터 라이선스

refractiveindex.info 데이터베이스는 퍼블릭 도메인(CC0 1.0)으로 제공됩니다. 관리자는 다음 인용을 요청합니다.
M. N. Polyanskiy, "Refractiveindex.info database of optical constants",
*Sci. Data* **11**, 94 (2024). 내장 레코드는 각각 원 측정 출처도 명시합니다. `tools/build_physmat_tables.py`는 로컬 데이터베이스 사본에서 내장 표를 다시 생성합니다. Ciddor 공기 모델과 Hust & Lankford 열전도율 모델은 데이터베이스 데이터를 담지 않고 출판된 식과 상수를 계산합니다.

온도 표는 Ho, Powell, Liley, *J. Phys. Chem. Ref. Data* **1**, 279 (1972)의 수치(사실)를 표마다 쪽을
밝혀 인용합니다(© 1972 미국 상무부 장관, 미국을 대표). 들어간 범위의 고체 점만 옮기고 그림이나 글은
옮기지 않습니다. 전기전도도 표는 R. A. Matula, *J. Phys. Chem. Ref. Data* **8**, 1147 (1979)(구리, p. 1161)와
P. D. Desai, H. M. James, C. Y. Ho, *J. Phys. Chem. Ref. Data* **13**, 1131 (1984)(알루미늄, p. 1133)의
인쇄된 비저항을 인용합니다(© 미국 상무부 장관, 미국을 대표, 저작권은 American Institute of Physics와
American Chemical Society에 양도). 들어간 범위의 점만 옮깁니다. 비교 모형은 미국 정부 저작물인 Hust와
Lankford의 NBSIR 84-3007입니다.

비열 표는 G. K. White, S. J. Collocott, *J. Phys. Chem. Ref. Data* **13**, 1251 (1984)(구리 Table 2, 텅스텐
Table 4)와 P. D. Desai, *J. Phys. Chem. Ref. Data* **15**, 967 (1986)(규소 Table 5)의 인쇄된 값을 쪽과 표를 밝혀
인용하고, 텅스텐 열전도율 표는 Ho, Powell, Liley의 p. 408을 인용합니다. 들어간 범위의 점만 옮기고 그림이나 글은
옮기지 않습니다. NIST-JANAF(NIST 표준 참조 자료, 15 U.S.C. 290e에 따라 저작권 확보)는 두 출처가 모두 인쇄한
온도의 비교 값과 상수 레코드의 단일 값으로만 인용하며, JANAF 표를 옮기지 않습니다. 나중에 더한 5종 레코드는
NIST·NBS 저작물(17 U.S.C. 105), JPCRD 논문, WebElements, 제조사 데이터 시트의 단일 값을 인용과 함께 옮깁니다.
`thermomechanical.json`의 각 값 `redistribution` 칸에 읽은 문구를 기록합니다.

전기 레코드는 하나의 값(사실)을 인용·쪽·표와 함께 인용합니다. 출처는 Matula(1979)와 Desai 등(1984)의 JPCRD
평가 자료, NBS Report 9869(미국 정부 저작물), NASA-CR-123775(NASA Technical Reports Server가 공공 이용 허용으로
표시), 그리고 WebElements, Copper Development Association, Wieland, Swiss Steel, Aerospace Specification Metals의
페이지와 자료표입니다. 텅스텐
전도도 표는 Desai, Chu, James, Ho, *J. Phys. Chem. Ref. Data* **13**, 1069 (1984), Table 5, p. 1094의 보정 비저항
점을 인용합니다. 이 글은 © the U.S. Secretary of Commerce on behalf of the United States이며, 저작권은 American
Institute of Physics와 American Chemical Society에 양도되었습니다. 들어간 범위의 고체 점만 복사하고 그림과 글은
복사하지 않습니다. `electrical.json`의 각 값에 있는 `redistribution`과 `terms_read` 필드가 읽은 고지를
기록합니다. 이용 약관이 내용 복제를 제한하는 출처는 쓰지 않으며, 그 수치도 복사하지 않습니다.

비선형 레코드는 수치(사실)만, 각각 인용과 표를 붙여 인용합니다: 등급마다 SIJ Acroni 기술 자료표(2023;
"정보 제공 목적일 뿐 … 보증하지 않음", 복제 제한 문구 없음)와 Cogent Power의 Surahammars Bruks AB 등급
카탈로그(읽은 사본에 복제 문구 없음)의 전형 분극 세 개; Twizell과 Ogden, *J. Austral. Math. Soc. Ser. B*
**24**, 424 (1983)(© Australian Mathematical Society)의 Ogden 상수 여섯 개와 Connolly, Mackenzie, Comlekci
(ECCMR 2017) 수락 원고의 여섯 개. `nonlinear_materials.json`의 각 물성 `redistribution` 칸에 읽은 문구를
기록합니다.

## 자체 검증

```bash
# From the repository root
python -m pip install pytest -e "packages/physmat[rii]"
python -m pytest -q tests/physmat
```

출판된 값(용융 실리카 n_d = 1.4585, Si n(1.55 µm) = 3.4777, 사파이어/MgF2/CaF2 n_d, 금 ε(800 nm) ≈ −24 + 1.5i), 물리 제약(Im ε ≥ 0, ω_p에서 Drude 영점 교차, ε → ε∞), 손으로 계산한 식 2–9와 대조합니다. 합성 Drude–Lorentz 적합을 1e-3까지 복원하고, 400–1000 nm의 금 적합은 5 % 이내여야 합니다. 로컬 데이터베이스 사본이 있으면 3500개가 넘는 모든 레코드를 읽고 내장 값과 일치하는지도 검사합니다. Ciddor 공기 모델은 NIST Engineering Metrology Toolbox 표(Stone & Zimmerman; 300–1700 nm, −40~50 °C, 60–120 kPa, RH 0–100 %)의 값 14개를 1.5e-9 이내로 재현하고(측정 최대 0.75e-9, 표의 반올림 수준), 독립적으로 구현한 Birch & Downs 1994 수정 Edlén 식과 상온 조건에서 1.5e-8 이내로 일치하며(측정 최대 5.7e-9), Ciddor가 출판한 Z_a = 0.9995922115와 ρ_ws = 0.00985938 kg/m³를 재현하고, 극한 거동(p → 0에서 n → 1, 압력에 단조, 온도에 감소, 정상 분산)을 만족합니다. 열전도율 검증 기준은 [위 절](#금속-열전도율의-온도-의존성-hust--lankford-1984)에 있습니다.

## 라이선스

Apache License 2.0 — [LICENSE](../../../../../../packages/physmat/LICENSE), [NOTICE](../../../../../../packages/physmat/NOTICE)를 참조하세요.

Copyright 2026 Yongha Kim (FieldAlgo)

내장 광학 데이터에는 이 라이선스 부여가 적용되지 않습니다. 해당 데이터는 refractiveindex.info 데이터베이스에서 왔고 CC0 1.0(퍼블릭 도메인)입니다. 위 [데이터 라이선스](#데이터-라이선스)와 [NOTICE](../../../../../../packages/physmat/NOTICE)를 참조하세요. Apache-2.0 라이선스는 코드에 적용됩니다.

