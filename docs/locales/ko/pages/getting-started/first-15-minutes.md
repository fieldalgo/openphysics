# 처음 15분

[English](../../../../getting-started/first-15-minutes.md) | **한국어**

[문서 홈](../index.md) · [시작하기](index.md)

저장소에서 OpenPhysics를 설치하고, 열전도 모델 하나를 명령줄에서 실행하고, 같은 모델을 Studio에서
열어 값을 하나 바꾸고 결과가 바뀌는 것을 봅니다. 모델은 30 mm × 20 mm 판입니다. 왼쪽 변은 280 K,
오른쪽 변은 315 K이고 나머지 두 변은 단열이라 답을 미리 압니다. 온도는 왼쪽에서 오른쪽으로 선형이고
열유속은 균일합니다.

패키지는 PyPI에도 있습니다(`pip install openphysics`). 이 문서는 저장소의 예제 모델을 쓰므로 저장소를 복제해
설치합니다.

## 이 문서를 점검하는 방법

`tools/first_run_check.py`가 이 문서의 명령을 적힌 그대로 실행합니다. 점검하는 커밋을 공백과
비ASCII 글자가 든 이름의 폴더에 새로 복제하고, 새 홈 폴더와 사용자 site-packages 없이 실행해
출력을 아래 블록과 비교합니다. Linux에서는 3절과 4절도 브라우저에서 따라 합니다. 두 CI 작업이
이를 실행합니다.

- **Platform installed packages / first-run**: 고정한 버전으로, 모든 검증 실행에 포함됩니다.
  2026-12-22에 Ubuntu 24.04(Studio 단계 포함), macOS 15, Windows Server 2022(Windows PowerShell 5.1)에서
  통과했습니다.
- **Latest dependencies / first-run**: pip가 찾는 최신 버전으로 매일 실행하며 보고만 합니다. Ubuntu
  24.04(Studio 단계 포함)와 Windows Server 2022에서 돌고, 2026-12-22 현재 아직 실행된 적이 없습니다.

Studio 단계(3절과 4절)는 Linux에서만 점검합니다.

아래에 적은 시간은 2026-12-22에 손으로 실행한 값입니다(Ubuntu 24.04, Python 3.12.3). 복제 약 4초,
pip 캐시 없이 설치 23초, 실행 1초 미만입니다.

## 1. 복제와 설치

Git과 Python 3.12 이상이 필요합니다.

Linux와 macOS:

<!-- first-run: install-posix linux,macos -->
```bash
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -e packages/galerkin -e packages/galerkin-refsol -e packages/meshine -e packages/gmshio -e "packages/physmat[rii]" -e "packages/simcase[studio]" -e packages/sipi
```

Python 3.12 이상의 이름이 `python3`이면(`python3 --version`) 셋째 줄에 그 이름을 씁니다.

Windows PowerShell:

<!-- first-run: install-windows windows -->
```powershell
git clone https://github.com/fieldalgo/openphysics.git
cd openphysics
py -3.12 -m venv .venv
.venv\Scripts\Activate.ps1
python -m pip install -e packages/galerkin -e packages/galerkin-refsol -e packages/meshine -e packages/gmshio -e "packages/physmat[rii]" -e "packages/simcase[studio]" -e packages/sipi
```

여기까지의 설치에는 3D 메셔 `meshloom`만 빠져 있습니다(`pip install meshloom`으로 더하거나, Rust 도구로 체크아웃에서
빌드합니다). 이 페이지에는 필요 없지만 [3D 형상 대부분에는 필요합니다](../capabilities.md#meshloom이-필요한-3d-형상).

아래 명령은 모두 환경을 켠 채 저장소 루트에서 실행합니다. bash와 PowerShell에서 같습니다. `packages/` 안에서는 패키지 디렉터리가
설치된 패키지를 가립니다.

## 2. 명령줄에서 열전도 모델 실행

모델은 [`examples/simcase/thermal_slab.json`](../../../../../examples/simcase/thermal_slab.json)입니다.
물리 항목은 다음과 같습니다.

<!-- first-run: show -->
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

<!-- first-run: run linux,macos,windows -->
```bash
python -m simcase validate examples/simcase/thermal_slab.json
python -m simcase run examples/simcase/thermal_slab.json -o heat_run
```

실행은 다음으로 끝납니다.

<!-- first-run: run-output -->
```text
temperature: 280 K to 315 K
generated_heat_rate_per_depth 0 W/m; outward_heat_rate_per_depth 3.40882877481e-12 W/m
heat through the boundary: 291.667 W/m in, 291.667 W/m out
results written to heat_run/  (summary.json, log.txt, model.json, fields.npz)
```

두 명령 모두 `I-DEFAULT-BOUNDARY` 알림 두 개도 출력합니다. 위와 아래 변에 조건이 없어 단열이라는
뜻입니다. `outward_heat_rate_per_depth`는 나가는 열에서 들어오는 열을 뺀 값입니다. 판 안에서 생기는 열이 없으므로
반올림 오차(3.4e-12 W/m)만 남습니다. 판을 지나는 열 291.667 W/m는 아래 닫힌 해에 높이 0.020 m를 곱한 값입니다.
`-o`에는 아직 없는 디렉터리를 줍니다. 실행마다 새 디렉터리를 고르세요.

저장된 장을 닫힌 형태의 해 q_x = −k ΔT / L = −12.5 × 35 / 0.030 W/m²와 비교합니다.

<!-- first-run: compare linux,macos,windows -->
```bash
python -c "import numpy as np; f = np.load('heat_run/fields.npz'); print('temperature', f['temperature'].min(), f['temperature'].max(), 'K'); print('mean heat flux', f['heat_flux'].mean(axis=0), 'W/m^2'); print('closed form qx', -12.5 * (315 - 280) / 0.030, 'W/m^2')"
```

<!-- first-run: compare-output -->
```text
temperature 280.0 315.0 K
mean heat flux [-1.45833333e+04  1.86618299e-11] W/m^2
closed form qx -14583.333333333334 W/m^2
```

장은 SI 단위입니다. `summary.json`이 배열마다 단위와 위치를 적습니다.
[정상 열전도 문서](../packages/simcase/thermal_steady2d.md)가 모든 키를 설명합니다.

## 3. Studio에서 열기

<!-- first-run: studio linux -->
```bash
python -m simcase.studio --no-browser
```

다음을 출력합니다.

<!-- first-run: studio-output -->
```text
simcase studio at http://127.0.0.1:8765/
```

브라우저에서 그 주소를 엽니다.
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

이 화면은 광 모드와 2D 열을 편집합니다. `examples/simcase`의 대부분처럼 다른 종류의 문서를 **Open…**으로 고르면
작업 공간(`http://127.0.0.1:8765/workspace`)에서 열라고 안내합니다. 작업 공간은 그 문서를 실행하거나, `python -m simcase run`으로
실행하라고 알려 줍니다.

## 실패할 때

아래 메시지는 따로 적지 않으면 Linux에서 재현한 것입니다.

- **`venv` 모듈이 없음(Debian, Ubuntu).** `python3.12 -m venv .venv`가 다음을 출력합니다.

  <!-- first-run: show -->
  ```text
  The virtual environment was not created successfully because ensurepip is not
  available.  On Debian/Ubuntu systems, you need to install the python3-venv
  package using the following command.

      apt install python3.12-venv
  ```

  그 패키지를 (`sudo`로) 설치하고 `.venv`를 지운 뒤 다시 만듭니다.
- **Python이 3.12보다 오래됨.** 설치가 다음으로 멈춥니다.

  <!-- first-run: show -->
  ```text
  ERROR: Package 'galerkin' requires a different Python: 3.11.18 not in '>=3.12'
  ```

  Python 3.12 이상으로 환경을 만듭니다.
- **컴파일러 없음.** 필요 없습니다. 모든 의존 패키지가 wheel로 설치됩니다(`--only-binary=:all:`로도 설치에 성공).
- **pip가 닿지 못하는 프록시.** pip가 다섯 번 다시 시도한 뒤 실패합니다.

  <!-- first-run: show -->
  ```text
  WARNING: Retrying (Retry(total=4, connect=None, read=None, redirect=None, status=None)) after connection broken by 'ProxyError('Cannot connect to proxy.', ...)'
  ERROR: Could not find a version that satisfies the requirement setuptools>=77 (from versions: none)
  ```

  `HTTPS_PROXY`를 프록시 주소로 정하거나, 네트워크 관리자에게 주소를 물어봅니다.
- **공백이나 비ASCII 글자가 든 폴더 이름**은 됩니다. 점검이 그런 폴더에서 실행됩니다.
- **8765번 포트를 이미 씀**(아직 실행 중인 Studio나 다른 프로그램):

  <!-- first-run: show -->
  ```text
  ERROR:    [Errno 98] error while attempting to bind on address ('127.0.0.1', 8765): address already in use
  ```

  다른 Studio를 멈추거나, 이 Studio를 `--port 8766`으로 시작해 그 포트를 엽니다.
- **Windows: 스크립트 실행이 꺼져 있음.** Restricted 실행 정책(Windows 클라이언트 판의 기본값)에서는
  `.venv\Scripts\Activate.ps1`이 거부됩니다. CI 러너에서 시험 스크립트로 받은 메시지입니다.

  <!-- first-run: show -->
  ```text
  File D:\a\_temp\probe.ps1 cannot be loaded because running scripts is disabled on this system. For more information, 
  see about_Execution_Policies at https:/go.microsoft.com/fwlink/?LinkID=135170.
  ```

  점검은 이 문서를 RemoteSigned 정책에서 실행하며, 그 정책은 이를 허용합니다.
  `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`를 실행한 뒤 PowerShell을 새로 엽니다.

## 다음

- [OpenPhysics로 풀 수 있는 문제](../capabilities.md): 모든 기능과 그것을 실행하는 곳.
- 내 열전도 모델은 [Studio의 정상 열전도](../packages/simcase/thermal_studio.md)와
  [층상 벽 튜토리얼](../packages/simcase/layered_wall_tutorial.md).
- 광 모드는 [내 도파관 해석하기](../packages/simcase/waveguide_tutorial.md).
