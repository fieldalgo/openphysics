# 튜토리얼: 내 도파관 해석하기

[English](../../../../../packages/simcase/waveguide_tutorial.md) | **한국어**

이 튜토리얼은 제공 예제인 실리콘 strip에서 시작해 내 도파관 단면까지 갑니다.
유효 굴절률 n_eff, 모드장, 파장 sweep의 군굴절률을 얻고, 그 값을 믿어도 되는지
알려 주는 점검을 익힙니다. 아래의 모든 Python 블록과 `python -m simcase` 명령은
`tests/simcase/test_waveguide_tutorial.py`가 설치된 패키지로 실행하며, 출력 숫자가
여기 보인 출력과 마지막 자리 1 이내로 같아야 통과합니다(컴퓨터에 따라 그만큼 다를 수
있습니다).

런타임 패키지가 설치되어 있어야 합니다. 설치 명령은
[패키지 개요](overview.md)를 보세요. Studio(브라우저 편집기, 8단계)에는 `studio`
extra가 필요합니다. 저장소의 `packages/`, `tests/` 폴더 밖의 작업 폴더에서
실행하세요.

## 1. 예제 실행

```bash
python -m simcase example soi_strip -o strip.json
python -m simcase run strip.json -o strip_results
```

`strip.json`은 실리카 안의 500 × 220 nm 실리콘 코어를 1.40–1.70 µm의 일곱 파장에서
전체 벡터 모드로 풀도록 기술합니다. 실행하면 파장마다 두 모드의 n_eff를 출력하고
(예: `vacuum_wavelength 1.55 um: n_eff = 2.444060, 1.771237`)
`strip_results/`를 씁니다(7단계). 첫 모드는 TE 계열(전기장이 주로 x 방향),
둘째는 TM 계열 모드입니다.

## 2. Python에서 문서를 읽고 바꾸기

JSON 파일과 `simcase.examples.SOI_STRIP`은 같은 문서입니다. 딕셔너리로 고친 뒤
실행합니다. 편집하는 동안에는 단일 파장이 빠릅니다.

```python
import copy
from simcase import Document, examples, run

def solve(doc):
    result = run(Document.from_dict(doc), verbose=False)
    return result.effective_index[0]

strip = copy.deepcopy(examples.SOI_STRIP)
strip["study"] = {"type": "single"}
print(" ".join(f"{n:.4f}" for n in solve(strip)))
```

```text
2.4441 1.7712
```

형상 숫자는 형상의 `length_unit`, 여기서는 `"um"`을 따르고, 그 밖의 모든 길이는 자기 단위를
함께 씁니다(`"0.02 um"`, `"1550 nm"`). 사각형을 바꿔 코어 폭을 450 nm로 만듭니다(`x`는 왼쪽 끝,
`y`는 아래쪽 끝).

```python
narrow = copy.deepcopy(strip)
narrow["geometry"]["shapes"][0].update(x=-0.225, w=0.45)
print(" ".join(f"{n:.4f}" for n in solve(narrow)))
```

```text
2.3520 1.7341
```

## 3. 형상: strip, rib, 다각형

형상은 `rect`, `circle`, `polygon`입니다. 나중 형상이 앞 형상을 잘라 내고, 나머지
영역은 배경 재료가 채웁니다. rib은 창 전체를 가로지르는 얇은 slab 위에 rib을 얹은
것입니다.

```python
rib = copy.deepcopy(strip)
rib["geometry"]["shapes"] = [
    {"name": "slab", "type": "rect", "x": -1.5, "y": 0.0, "w": 3.0, "h": 0.09,
     "material": "physmat:Si", "element_size": "0.02 um"},
    {"name": "rib", "type": "rect", "x": -0.25, "y": 0.0, "w": 0.5, "h": 0.22,
     "material": "physmat:Si", "element_size": "0.02 um"},
]
rib["physics"]["em1"]["mode_count"] = 1
print(f"{solve(rib)[0]:.4f}")
```

```text
2.5669
```

모드를 하나만 요청하는 이유는 6단계에서 설명합니다. 다각형은 꼭짓점을 차례로
받습니다. 다음은 아래 폭 500 nm, 위 폭 440 nm의 기울어진 측벽 strip입니다.

```python
sloped = copy.deepcopy(strip)
sloped["geometry"]["shapes"][0] = {
    "name": "core", "type": "polygon", "material": "physmat:Si", "element_size": "0.02 um",
    "points": [[-0.25, 0.0], [0.25, 0.0], [0.22, 0.22], [-0.22, 0.22]],
}
print(" ".join(f"{n:.4f}" for n in solve(sloped)))
```

```text
2.3922 1.7495
```

## 4. 재료

라이브러리 재료는 `"physmat:Si"`처럼 physmat의 정확한 이름으로 씁니다. 내장 재료는 19종이며
`Si`, `SiO2`, `Si3N4`, `LiNbO3`, `vacuum` 등이 있습니다. 내장 재료는 분산을 담고 있어 sweep의
각 파장이 자기 굴절률을 씁니다. 접두어 없는 이름은 문서 자체의 `materials` 표의 재료이며,
`refractive_index`를 상수나 Sellmeier 모델로 줍니다. 공명 파장은 단위를 함께 씁니다.

```python
import physmat

print(len(physmat.names()), "built-in materials")
nitride = copy.deepcopy(strip)
nitride["materials"] = {
    "my_sin": {"refractive_index": 2.0},
    "my_glass": {"refractive_index": {
        "model": "sellmeier", "reference_medium": "vacuum",
        "terms": [{"strength": 0.6961663, "resonance_wavelength": "0.0684043 um"},
                  {"strength": 0.4079426, "resonance_wavelength": "0.1162414 um"},
                  {"strength": 0.8974794, "resonance_wavelength": "9.896161 um"}]}},
}
nitride["geometry"]["background"]["material"] = "my_glass"
nitride["geometry"]["shapes"][0].update(material="my_sin", x=-0.6, w=1.2, h=0.4)
nitride["physics"]["em1"].update(effective_index_threshold=1.45, mode_count=1)
print(f"{solve(nitride)[0]:.4f}")
```

```text
19 built-in materials
1.6658
```

두 정식화 모두 수동 흡수 재료를 받습니다. [흡수 모드](lossy_modes.md)의 n+ik 예제,
복소 굴절률, exp(−iωt) 규약에서의 양의 dB/m 손실(Im n_eff > 0이 감쇠)을 참고하세요.
금속은 명시적 `target_effective_index`가 필요하며 표면 플라즈몬에는 full-vector를 사용합니다. `physmat`이 읽을 수 있는
refractiveindex.info 데이터베이스는 문서에서 쓸 수 없습니다.

## 5. 창과 메시 점검

영역 가장자리는 열린 공간이 아니라 완전 전기 도체(`"pec"`)이고, 메시는
유한합니다. 실행은 [둘의 오차를 셈해](#실행이-셈하는-것) 크게 벗어나면 경고하지만, 직접 하는 점검을 대신하지는 않습니다. 하나씩 바꿔 n_eff가 얼마나
움직이는지 보세요.

```python
def changed(edit):
    doc = copy.deepcopy(strip)
    edit(doc)
    return f"{solve(doc)[0]:.5f}"

def wider_window(doc):
    doc["geometry"]["domain"] = {"xmin": -3.0, "xmax": 3.0, "ymin": -2.4, "ymax": 2.4}

def finer_core(doc):
    doc["geometry"]["shapes"][0]["element_size"] = "0.01 um"

def finer_outside(doc):
    doc["mesh"]["element_size"] = "0.125 um"
    doc["mesh"]["grading"].update(near="0.01 um", far="0.08 um")

def finer_both(doc):
    finer_core(doc)
    finer_outside(doc)

print("as supplied  ", changed(lambda doc: None))
print("window x2    ", changed(wider_window))
print("core mesh /2 ", changed(finer_core))
print("outside /2   ", changed(finer_outside))
print("both /2      ", changed(finer_both))
```

```text
as supplied   2.44406
window x2     2.44390
core mesh /2  2.44459
outside /2    2.44614
both /2       2.44634
```

이 strip에서 창은 충분히 큽니다. 창을 두 배로 해도 n_eff는 약 2e-4 움직이며, 이는 같은 밀도의
두 메시 사이 차이와 같은 크기입니다. 하지만 제공 메시는 n_eff가 적어도 2e-3 낮고
(둘 다 세분화해도 n_eff가 아직 오름), 그 오차 대부분은 코어 바깥에 있습니다. 형상의
`element_size`는 그 형상 안의 요소 크기를, `mesh.element_size`와 `mesh.grading`은 형상 주변의
요소 크기를 정하는데, 모서리 근처에서는 장이 여전히 빠르게 변합니다. 필요한
정밀도에서 n_eff가 더 바뀌지 않을 때까지 둘을 함께 세분화하세요. 장이 창
가장자리에 닿으면 창을 키워야 합니다. 이 두 점검은 새 형상마다 직접 해야 합니다.

### 실행이 셈하는 것

실행은 닫힌 창의 갇힌 모드마다 정규화 지수 b = (n_eff² − n_ref²) / (n_max² − n_ref²)의 오차를 셈합니다. n_ref는 n_eff보다 작은 굴절률 가운데 가장 큰
것입니다. 0.04를 넘으면 경고합니다(`--strict`는 3으로 끝나고 `physics.<name>.accept`로 확인).

- **`W-MODE-WINDOW`: 상자가 작음.** 벽 옆의 장에서 exp(−κx)로 줄어드는 자유로운 꼬리의 진폭 A를 얻습니다. 장을 0으로 잡는 벽은 β²을 2κ∮A² dl / ∫|E|² dA만큼
  낮추고, 기울기를 0으로 잡는 벽은 그만큼 높입니다. 벡터 모드에서 벽이 0으로 잡는 성분의 꼬리는 벽에서 조금 안쪽, 그 성분이
  메시의 잡음보다 작지 않은 곳에서 잽니다. 메시지는 벽마다 얼마나 옮길지 말합니다. 모드의 유효 굴절률보다 큰 재료가 닿은 벽,
  이를테면 rib의 slab이 닿은 벽에서는 κ² = β² − β_f²이며, β_f는 그 벽을 따라 놓인 층만의 값입니다. 그래도 꼬리가 없는 벽은 대칭면으로 보고 세지 않습니다.
  그런 층이 마주 보는 두 벽을 지나고 모드가 두 벽의 β_f보다 낮으면, 장을 0으로 잡는 벽이 모드를 누른 것이므로 b가 그 차이의 두 배만큼 틀렸다고 봅니다.
- **`W-WAVELENGTH-MESH`: 메시가 거침.** 오차는 c ∫h²|k²ε − β²|²|E|² dA / ∫|E|² dA이며, c는 스칼라 모드에서 0.08, 벡터 모드에서 0.05입니다. 둘 다 유도한 값이 아니라
  고른 값입니다. 메시지는 영역의 이름과 요소의 크기를 말합니다. 모드의 [손실](pml_modes.md#손실에-메시가-충분히-고운가)은 따로 추정하며 같은 코드로 알립니다.
- **모드가 더 있을 수 있음.** 요청보다 적은 모드를 찾으면, 클래딩 굴절률 아래의 첫 모드를 봅니다. 도파로가 없다면 벽만으로 상자의 가장 낮은 모드가
  (π/w)² + (π/h)²을 잃습니다. 잃은 것이 그 절반보다 적은 모드는 도파로가 붙들고 있는 것이라, 상자가 더 크면 갇힐 수 있습니다. 그때 `W-MODE-WINDOW`가 그렇게
  말합니다. 스칼라 문서에는 클래딩을 적는 키가 없으므로, 도파로의 재료가 닿지 않는 벽의 가장 큰 굴절률(rib이면 기판)을 클래딩으로 봅니다. 모든 모드가 그보다 낮으면 갇힌 모드가
  없다고 말합니다. 벡터 모드를 하나도 찾지 못하면 거부하는 문장이 같은 까닭을 말하거나, 그 모드가 상자의 것이라고 말합니다.

| 새 도파로 500개(전기벽과 자기벽 속의 둥근 섬유, 비대칭 판)를 정확한 모드와 견주어 판정 | 문턱 | 측정 |
|---|---|---|
| b가 0.05 넘게 틀렸는데 경고 없음 | 없음 | 37개 중 0 |
| 모든 모드가 0.01 안인데 경고 | 5 % 이하 | 296개 중 1개 |
| 경고한 87개를 말한 대로 많아야 두 번 다시 풂 | 0.05 이하, 여전히 경고 10 % 이하 | 모두 0.05 안, 1개는 여전히 경고 |
| b > 0.02인 모드를 잃은 도파로에 알림 | 80 % 이상 | 4개 중 4개 |
| 잃은 모드 없이 요청보다 적게 찾은 도파로에 알림 | 20 % 이하 | 183개 중 14개 |

b가 0.02보다 작은 모드를 잃은 둘에는 알리지 않았습니다. 처음에는 대칭면 사이의 폭을 상자의 폭으로 세어, 잃은 모드가 없는 169개 중 107개에 알렸습니다
(**등록했으나 미충족**).

독립 검토가 다른 모양의 도파로 118개(rib, 두 심, 굴절률이 낮은 덮개, 실리콘 선)를 작은 상자와 큰 상자에서 풀었습니다. 0.01 안에서 맞은 38개 중 2개에 경고했고
둘 다 두 심이었습니다. 모드를 잃은 6개 중 실리콘 선 1개에는 알리지 않았습니다. rib 가까이의 옆벽을 알아채지 못했으므로 위의 slab 규칙을 더하고 새 rib 100개로
판정했습니다. b가 0.05 넘게 틀린 28개를 모두 알렸고(전의 규칙은 10개를 놓침), 0.01 안인 30개 중 2개에 경고했는데 전의 규칙도 그랬습니다. 둘째 검토는 따로 만든
rib을 풀었습니다. 0.01 안인 벡터와 스칼라 모드 37개 중 6개에 경고했고 모두 벡터였습니다(**등록했으나 미충족**: 헛된 경고 5 % 이하). 모드에 거의 없는
성분의 잡음을 꼬리로 본 탓입니다.

위처럼 안쪽에서 재는 규칙은 벡터 rib과 다른 모양의 새 표본에서 판정했습니다. 0.05 넘게 틀린 모드 13개 중 2개(0.052와 0.054)에 알리지 않았습니다(**등록했으나 미충족**: 알리지 않은
것 0). 규칙은 장에서 오차를 셈하며, 문턱 바로 위에서는 여유가 없습니다. 0.01 안인 104개 중 4개에 경고했고, 0.05 넘게 틀린 둥근 섬유 7개는 모두 알렸습니다. rib만 보면 헛된 경고가
더 잦습니다. 다른 표본의 벡터 rib 105개에서 틀린 9개는 모두 알렸고, 0.01 안인 49개 중 5개에 경고했습니다(전의 규칙은 9개).

자기벽으로 반을 자르고 0.05 넘게
틀린 스칼라 rib 59개 중 8개에 알리지 않았습니다. 그중 6개는 기판 굴절률 아래로 눌린 것이어서, 위의 클래딩을 정하는 규칙을 더했습니다. 새 스칼라 rib에서는 온 rib
33개 중 0개, 반쪽 53개 중 1개(0.10 틀림)에 말이 없고, 0.01 안인 59개 중 경고한 것은 없습니다. 대칭면으로 자른 도파로 120개에서 그 면을 말한 적은 없습니다. PML, 굽힘, `target_effective_index`, 부분공간 추적을 쓰는 실행은 판정하지 않습니다.

## 6. rib 함정: slab 모드

rib의 slab은 자체 모드를 안내하며, 창 가장자리가 전기 벽이면 이 모드가 추가 해로
나타납니다. `effective_index_threshold`는 n_eff 탐색의 하한이고, strip 예제의 1.45는 이 모드들을
들여보냅니다. rib에 모드 넷을 요청하고 창을 넓혀 보세요.

```python
def rib_modes(half_width, threshold=1.45, modes=4):
    doc = copy.deepcopy(rib)
    doc["geometry"]["domain"].update(xmin=-half_width, xmax=half_width)
    doc["geometry"]["shapes"][0].update(x=-half_width, w=2 * half_width)
    doc["physics"]["em1"].update(mode_count=modes, effective_index_threshold=threshold)
    return " ".join(f"{n:.4f}" for n in solve(doc))

print("half width 1.5:", rib_modes(1.5))
print("half width 3.0:", rib_modes(3.0))
print("threshold 2.2: ", rib_modes(1.5, threshold=2.2))
```

```text
half width 1.5: 2.5669 2.1157 2.0798 2.0422
half width 3.0: 2.5668 2.1124 2.0952 2.0904
threshold 2.2:  2.5669
```

rib 모드 2.5669는 창이 바뀌어도 거의 움직이지 않습니다. 나머지는 90 nm 맨 slab의
TE 모드(n_eff 2.104) 근처에 있고 창 폭에 따라 바뀝니다. 내 rib의 모드가 아니라 벽
사이를 오가는 slab 모드입니다. `effective_index_threshold`를 slab 자체의 n_eff보다 높이면
제외됩니다. 2.2로 같은 네 모드를 요청하면 rib 모드만 돌아오고, 로그에 더 적게
찾았다고 남습니다. rib에서는 장도 보세요. slab 모드는 slab 전체로 퍼집니다.

## 7. 파장 sweep과 군굴절률

파장 sweep은 지점마다 각 모드를 추적하고, sweep 전체의 유한차분으로 군굴절률
`n_g = n_eff - λ dn_eff/dλ`도 줍니다.

```python
result = run(Document.from_dict(examples.SOI_STRIP), verbose=False)
i = list(result.vacuum_wavelength).index(1.55e-6)    # metres
print(f"n_eff {result.effective_index[i, 0]:.4f}  n_g {result.group_index()[i, 0]:.4f}")
```

```text
n_eff 2.4441  n_g 4.1923
```

군굴절률에도 n_eff와 같은 메시 점검이 필요하고, 유한차분에 충분히 촘촘한 파장
간격도 필요합니다.

한 파장에서는 `"study": {"type": "single"}`을 그대로 두고
`"results": {"group_index": {"wavelength_step": "1 nm"}}`를 더하세요. 실행은 같은
메시를 λ ∓ 1 nm에서도 풀고(시간은 약 세 배) 모드마다 `group_index`를 저장합니다.
대응시키지 못한 모드는 이유와 함께 `null`입니다([단일 study의 군굴절률](group_index.md)).

`result.save("strip_results")`(또는 `python -m simcase run`)는 1단계의 폴더를
씁니다.

| 파일 | 내용 |
|---|---|
| `summary.json` | 단위를 붙인 SI 값: study 지점·모드별 진공 파장과 `effective_index`, `group_index`, 저장 배치 `field_layout`, 메시 통계, 시간, 모드 추적, 진단, `defaults_applied`, `mode_postprocessing`(전력·구속·중첩과 단위) |
| `fields.npz` | `node_coordinates`(m)와 삼각형, 원시 벡터장 계수, 삼각형 중심의 전기장(Ex, Ey, Ez), 그리고 `unnormalized_mode_power`·`confinement_factor`·`unnormalized_field_overlap`. `numpy.load(..., allow_pickle=False)`로 읽음 |
| `results.png` | 메시, 첫 모드의 \|E\|, sweep |
| `log.txt`, `model.json` | 실행 로그와 실행한 문서 그대로 |

장 진폭은 상대값(가장 큰 중심 \|E\|가 1)이며 와트나 V/m가 아닙니다. 배열은
[패키지 개요](overview.md#벡터-장과-단일-지점-study)에 있습니다.

### 모드 후처리

`fields.npz`의 `confinement_factor[p, m]`은 `region_names`의 영역마다 모드 에너지(`Re eps_r |E|^2`)의
비율을 담으므로 스트립의 코어 구속률은 `core` 항목이며 행의 합은 1입니다.
`unnormalized_mode_power[p, m]`은 저장 진폭을 V/m로 읽을 때 장이 전달하는 전력(와트)이고(장을
`sqrt(Re unnormalized_mode_power)`로 나누면 1 W 모드), `unnormalized_field_overlap`은 m^2 단위의 행렬
`int conj(E_a) . E_b dA`입니다. JSON에
`"results": {"mode_overlap": {"gaussian": {"beam_waist_radius": "0.3 um", "position": ["0 um", "0.11 um"]}}}`를
추가하면 그 1/e 반지름의 x 편광 Gaussian 빔이 각 모드에 결합하는 비율 `coupling_efficiency`도
저장됩니다. 정확한 절차와 단위는 [패키지 개요](overview.md#모드-후처리)에 있습니다.

ParaView에서 모드를 보려면 `simcase[export]`를 설치하고 새 디렉터리에 파장마다 VTU 하나와
`.pvd` 컬렉션을 씁니다.

```python
from simcase.export import export_sweep
export_sweep("strip_results/fields.npz", "strip_results/paraview")
```

컬렉션의 timestep은 미터 단위의 진공 파장이고 점은 미터이며, 각 VTU에는
`unnormalized_electric_field_mode_0_real`/`_imag`(요소중심 셀 데이터),
`unnormalized_electric_field_z_mode_0_real`/`_imag`(점 데이터), `regions`가 들어갑니다. 단일 지점 결과는 `export_fields`로
내보냅니다. [ParaView로 보기](overview.md#paraview로-보기)를 참고하세요.

## 8. Studio에서 같은 모델

[패키지 개요](overview.md#브라우저-ui)대로 `studio` extra를 설치한 뒤 실행합니다.

```bash
simcase-studio
```

Studio는 이 strip 예제로 열립니다. 내 JSON 파일을 열고, 형상·재료·메시를 고치고,
실행해 n_eff, sweep, \|E\|·\|Ex\|·\|Ey\|·\|Ez\| 장을 봅니다. 위 명령과 같은 엔진을
씁니다.

## 한계

- 수동 흡수는 지원합니다. 이득·복소 subspace-v1 추적은 제외합니다.
- 기판 누설·일정 반경 굽힘은 [PML 모드 계약](pml_modes.md)을 따릅니다. 면별 두께와 목표 지수를
  지정하고 전체 후보 진단을 확인한 뒤 메시·창·두께·강도를 각각 바꿔 검증합니다.
  정규화와 추적은 물리창을 사용하며 총 감쇠에는 흡수와 방사가 포함됩니다.
- 창 가장자리는 열린 경계가 아니라 벽(PEC 또는 PMC)입니다. 완전 정합층(PML)이 없어
  굽힘·누설 손실은 계산하지 않습니다.
- 곧은 도파관만: 굽힘도, 도파관을 따른 전파도 없습니다.
- n_eff의 창·메시 수렴 자동 점검이 없습니다. 5단계를 직접 하세요. 메시 탓에
  [손실](pml_modes.md#손실에-메시가-충분히-고운가)이 틀리면 실행이 경고합니다.
- `effective_index_threshold`는 직접 고르는 탐색 경계이며, 솔버가 모든 유도 모드를 찾았음을
  증명하지 않습니다.
- 스칼라 정식화(`"formulation": "scalar"`)는 고대비 코어에 근사입니다. 이 strip에서
  2.444 대신 2.611입니다.
