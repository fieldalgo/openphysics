# 처음 15분

[English](../../../../getting-started/first-15-minutes.md) | **한국어**

[문서 홈](../index.md) · [시작하기](index.md)

저장소에서 OpenPhysics를 설치하고, 열전도 모델 하나를 명령줄에서 실행하고, 같은 모델을 Studio에서
열어 값을 하나 바꾸고 결과가 바뀌는 것을 봅니다. 모델은 30 mm × 20 mm 판입니다. 왼쪽 변은 280 K,
오른쪽 변은 315 K이고 나머지 두 변은 단열이라 답을 미리 압니다. 온도는 왼쪽에서 오른쪽으로 선형이고
열유속은 균일합니다.

패키지는 아직 PyPI에 없습니다. 저장소를 복제해 설치합니다.

## 실행한 것

아래 Linux 명령은 2026-12-22에 Ubuntu 24.04, Python 3.12.3에서 새로 복제한 저장소와 새 가상 환경으로
실행했고, 보이는 출력은 모두 그 실행에서 옮겼습니다. macOS와 Windows 명령은 이 문서를 위해
**실행하지 않았습니다**. CI는 그 시스템에서 패키지를 설치하고 시험하지만([플랫폼 지원](../overview.md#검증과-플랫폼-지원))
이 단계를 시험하지는 않습니다. 시간은 이 기계에서 걸린 값입니다. 복제 약 4초, pip 캐시 없이 설치 23초,
실행 1초 미만입니다.

## 1. 복제와 설치

Git과 Python 3.12 이상이 필요합니다.

Linux(실행함):

```bash
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -e packages/galerkin -e packages/galerkin-refsol -e packages/meshine -e packages/gmshio -e "packages/physmat[rii]" -e "packages/simcase[studio]" -e packages/sipi
```

macOS(실행하지 않음): 같은 명령입니다. `python3`가 Python 3.12 이상이면 `python3.12` 대신 씁니다.

Windows PowerShell(실행하지 않음):

```powershell
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
py -3.12 -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install -e packages/galerkin -e packages/galerkin-refsol -e packages/meshine -e packages/gmshio -e "packages/physmat[rii]" -e "packages/simcase[studio]" -e packages/sipi
```

아래 명령은 모두 환경을 켠 채 저장소 루트에서 실행합니다. `packages/` 안에서는 패키지 디렉터리가
설치된 패키지를 가립니다.

## 2. 명령줄에서 열전도 모델 실행

모델은 [`examples/simcase/thermal_slab.json`](../../../../../examples/simcase/thermal_slab.json)입니다.
물리 항목은 다음과 같습니다.

```json
"heat1": {
  "type": "thermal.steady2d",
  "thermal_conductivity": "12.5 W/(m K)",
  "heat_source_density": "0 W/m^3",
  "prescribed_temperature": {
    "left": "280 K",
    "right": "315 K"
  }
}
```

점검한 다음 실행합니다.

```bash
python -m simcase validate examples/simcase/thermal_slab.json
python -m simcase run examples/simcase/thermal_slab.json -o heat_run
```

실행은 다음으로 끝납니다.

```text
temperature: 280 K to 315 K
generated_heat_rate_per_depth 0 W/m; outward_heat_rate_per_depth 3.40882877481e-12 W/m
results written to heat_run/  (summary.json, log.txt, model.json, fields.npz)
```

두 명령 모두 `I-DEFAULT-BOUNDARY` 알림 두 개도 출력합니다. 위와 아래 변에 조건이 없어 단열이라는
뜻입니다. 판 안에서 생기는 열이 없으므로 나가는 열은 반올림 오차(3.4e-12 W/m)까지 맞습니다.
`-o`에는 아직 없는 디렉터리를 줍니다. 실행마다 새 디렉터리를 고르세요.

저장된 장을 닫힌 형태의 해 q_x = −k ΔT / L = −12.5 × 35 / 0.030 W/m²와 비교합니다.

```bash
python -c "
import numpy as np
fields = np.load('heat_run/fields.npz')
print('temperature', fields['temperature'].min(), fields['temperature'].max(), 'K')
print('mean heat flux', fields['heat_flux'].mean(axis=0), 'W/m^2')
print('closed form qx', -12.5 * (315 - 280) / 0.030, 'W/m^2')
"
```

```text
temperature 280.0 315.0 K
mean heat flux [-1.45833333e+04  1.86618299e-11] W/m^2
closed form qx -14583.333333333334 W/m^2
```

장은 SI 단위입니다. `summary.json`이 배열마다 단위와 위치를 적습니다.
[정상 열전도 문서](../packages/simcase/thermal_steady2d.md)가 모든 키를 설명합니다.

## 3. Studio에서 열기

```bash
python -m simcase.studio --no-browser
```

`simcase studio at http://127.0.0.1:8765/`를 출력합니다. 브라우저에서 그 주소를 엽니다.
Studio는 로컬 도구이니 신뢰할 수 없는 네트워크에 두지 마세요.

1. **Open…**을 누르고 `examples/simcase/thermal_slab.json`을 고릅니다. 오른쪽 위 상태가
   *steady thermal valid*가 됩니다.
2. **Validate**, 그다음 **Run**을 누릅니다. 실행은 약 0.6초 걸렸고 상태는
   *steady thermal result ready*가 됩니다.
3. **Results** 탭을 엽니다. 온도는 280 K(파랑, 왼쪽)에서 315 K(주황, 오른쪽)까지이고, 옆의 표는
   명령줄의 열 흐름률을 되풀이합니다.
4. **thermal field**에서 **qx (W/m², cells)**를 고릅니다. 모든 셀이 2절의 닫힌 형태 값
   −14583.33 W/m²입니다.

## 4. 값을 바꾸고 결과 보기

1. **JSON** 탭에서 `"315 K"`를 `"350 K"`로 바꿉니다.
2. **Apply JSON**, 그다음 **Validate**와 **Run**을 누릅니다.
3. **Results**에서 온도는 이제 280 K에서 350 K까지이고 qx는 −29166.67 W/m²입니다. 온도 차가 두 배이니
   열유속도 두 배입니다.

**Download JSON**은 고친 문서를 저장합니다. 2절처럼 `python -m simcase run`으로 실행할 수 있습니다.
Studio는 그 터미널에서 Ctrl+C로 멈춥니다.

## 다음

- [OpenPhysics로 풀 수 있는 문제](../capabilities.md): 모든 기능과 그것을 실행하는 곳.
- 내 열전도 모델은 [Studio의 정상 열전도](../packages/simcase/thermal_studio.md)와
  [층상 벽 튜토리얼](../packages/simcase/layered_wall_tutorial.md).
- 광 모드는 [내 도파관 해석하기](../packages/simcase/waveguide_tutorial.md).
