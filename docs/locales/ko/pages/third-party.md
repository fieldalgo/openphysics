# 제3자 소프트웨어·데이터·참고 자료

[English](../../../third-party.md) | **한국어**

OpenPhysics의 코드와 문서는 Apache-2.0입니다([LICENSE](../../../../LICENSE),
[NOTICE](../../../../NOTICE)). 이 문서는 저장소가 쓰는 제3자 구성 요소를 모두 나열하고,
각각을 어떻게 쓰는지와 어떤 조건인지 적습니다. Apache-2.0은 이들의 라이선스를 바꾸지
않습니다.

기계가 읽는 목록은 [`tools/third_party_licenses.json`](../../../../tools/third_party_licenses.json)입니다.
`tools/check_licenses.py`가 검증 환경마다 설치된 메타데이터와 파일 목록을 이 목록과 대조합니다
([자동 검사](#자동-검사) 참고).

## 쓰는 방식

| 방식 | 뜻 |
|---|---|
| runtime | 패키지의 기본 의존성. 실행 중 import함. pip로 따로 설치되며 함께 묶어 배포하지 않음 |
| optional | 시험이 아닌 extra(`simcase[studio]`, `simcase[export]`, `physmat[rii]`, 그림 extra). 그 안의 Python 라이브러리는 이 저장소에서 runtime 조건을 따름. extra가 설치하는 GPL 프로그램(`gmshio[gmsh]`)은 대신 external process로 다룸 |
| test | 시험 전용 extra(`test`, 레퍼런스 도구 비교용 `crosscheck`)나 시험 전용 도구. 사용자에게는 필요 없음 |
| tool | CI 빌드·패키징·업로드 도구. 패키지 코드가 import하지 않음 |
| external process | 따로 설치한 프로그램을 별도 프로세스로 실행하고 출력 파일만 읽음. 그 프로그램에 Python 모듈이 있어도 패키지 코드는 import하지 않음 |
| bundled | 제3자 휠을 올린 쪽이 그 휠 안에 넣어 배포하는 네이티브 라이브러리, 정적으로 링크된 코드, 글꼴, 런타임 파일 |
| data | 저장소에 옮겨 적거나 내려받는 수치·기록 |
| browser-served | 자체 패키지에 수정 없이 복사해 넣어 그 wheel·sdist에 담기고, Studio가 브라우저로 보내는 제3자 파일. [브라우저로 보내는 파일](#브라우저로-보내는-파일) 참고 |
| source-built executable | 사용자나 CI가 이 저장소의 스크립트로 고정된 제3자 소스에서 빌드하고, 그 소스를 정적으로 링크하는 프로그램. 자기 배포판의 플랫폼 휠로 릴리스하며 다른 배포판에는 담지 않음. [소스에서 빌드하는 실행 파일](#소스에서-빌드하는-실행-파일) 참고 |

## 라이선스 정책

프로젝트 정책이며 법률 자문이 아닙니다. 라이선스 조건은 세 층으로 판단합니다.

1. **이 저장소가 만들고·복사하고·빌드하고·링크하고·배포하는 것**: 소스 트리, 패키지의
   sdist·wheel(패키지 코드, README, LICENSE, NOTICE, 빌드 파일만 담고 시험·문서·예제는
   배포하지 않음), CI 산출물. [데이터와 출판 수치](#데이터와-출판-수치)에 적은 제3자 데이터(physmat에
   넣은 CC0-1.0 굴절률 표, galerkin-refsol의 출판 benchmark 수치)는 자기 조건을 따르고, 그 밖은
   Apache-2.0인 자체 저작물입니다. [브라우저로 보내는 파일](#브라우저로-보내는-파일)에 적은 수정하지
   않은 three.js 파일은 MIT 라이선스를 따릅니다. 그 밖에 저장소에 복사해 넣은 제3자 소스 코드는
   없고, 배포판은 의존성을 선언만 하고 담지 않습니다. 컴파일된 코드를 담은 패키지는 `meshloom` 하나입니다(CAD 작업기의 휠에는
   실행 파일이 있습니다. [소스에서 빌드하는 실행 파일](#소스에서-빌드하는-실행-파일) 참고). 그 wheel에는
   Rust 확장 모듈 하나가 있고, 여기에 PyO3와 그 작은 의존성, Rust 표준 라이브러리가 정적으로
   링크됩니다. 모두 허용형 라이선스이며 제3자 C·C++ 코드는 없습니다. 이들의 라이선스 전문은
   `THIRD_PARTY_NOTICES`에 담겨 배포되고, `tools/build_meshloom_notices.py`가 Cargo와 도구 모음의
   소스에서 만들고 CI에서 확인합니다. 허용형 라이선스가 없는 구성 요소는 거절합니다. wheel의
   `.dist-info/sboms`에는 같은 스크립트가 쓰는 CycloneDX SBOM
   (`packages/meshloom/meshloom-kernel.cyclonedx.json`)이 maturin이 만들 SBOM 대신 들어 있습니다. 링크되는
   crate(Cargo.lock의 SHA-256 포함)와 표준 라이브러리를 담고 시각·일련번호·로컬 경로가 없습니다.
   `check_distributions.check_wheel`은 그것이 체크아웃과 바이트가 같고 고지의 구성 요소를 같은 라이선스로
   정확히 나열할 것을 요구합니다.
2. **의존성 하나하나, 그 배포판이 스스로 선언한 라이선스로**: 기본 의존성, extra, 시험·도구
   의존성, 전이 의존성 포함.
   - 허용형 라이선스가 기본입니다.
   - 약한 copyleft(LGPL·MPL·CeCILL-C)는 많아야 선택 extra, 시험 extra, 도구까지 허용하며,
     수정하지 않은 채 따로 설치되게 합니다. 기본 의존성으로는 쓰지 않고, OpenPhysics는 그것을
     수정·복사·정적 링크하지 않으며 자체 코드에서 직접 로드하지도 않습니다(ctypes, cffi, 컴파일된
     확장).
   - MPL-2.0만은 기본 의존성이나 브라우저로 보내는 파일로도 쓸 수 있습니다. 조건은 수정하지 않고
     자기 파일로 두며(OpenPhysics 코드와 한 파일로 합치지 않음), 고지와 정확한 소스 위치를 밝히고,
     "Incompatible With Secondary Licenses" 표시가 없는 것입니다. MPL-2.0의 copyleft는 파일
     단위라 OpenPhysics 코드에는 조건이 생기지 않습니다(MPL-2.0 1.7, 3.2, 3.3절).
   - 이 저장소는 지금 위 두 규칙보다 엄격합니다. runtime·optional 의존성은 모두 허용형이고
     [자동 검사](#자동-검사)가 그렇게 유지하며, 시험 extra `crosscheck`는 허용형 레퍼런스 도구만
     설치합니다.
   - GPL 프로그램은 별도 프로세스로만 씁니다. 외부 레퍼런스 도구로 돌리거나, 선택 extra의
     백엔드(`gmshio[gmsh]`)로 돌립니다. import·링크·번들하지 않고 소스를 읽거나 복사하지
     않습니다.
   - AGPL과 다른 네트워크 copyleft 라이선스(SSPL, EUPL, OSL 등)는 패키지, 그 CI, 호스팅
     서비스 어디에도 쓰지 않습니다. 쓰더라도 비공개 연구 저장소에서 따로 실행하는 레퍼런스
     도구로만 씁니다.
   - 런타임 예외가 붙은 라이선스(`GPL-3.0-or-later WITH GCC-exception-3.1` 등)는 예외 문구의
     조건으로 판단하고 그 조건을 기록합니다. 이중 라이선스는 기대는 쪽을 기록합니다(FreeType:
     FreeType License, FTL).
3. **따로 설치되는 제3자 휠 안에 묶인 구성 요소**: 휠을 올린 쪽이 휠 안에 넣은 네이티브
   라이브러리, 정적으로 링크된 코드, 글꼴, 재배포용 런타임. 그쪽 배포물의 일부이고 그쪽 고지가
   다룹니다. 금지하지 않고 [묶인 구성 요소](#묶인-구성-요소)에 기록·검토합니다. OpenPhysics는
   이들을 수정·다시 빌드·다시 링크·복사·재배포하지 않고, 패키지 코드는 그 구성 요소를 가진
   패키지의 공개 Python API로만 닿습니다. 기록된 예외는 CI 진단 도구
   `tools/report_numeric_runtime.py` 하나입니다. 이 도구는 작업 로그에 커널 이름을 남기려고
   numpy에 묶인 OpenBLAS를 ctypes로 로드합니다(Linux에서는 묶인 GCC 런타임과 libquadmath도 함께
   로드됨). 패키지 코드가 아니고, 텍스트 보고서만 CI 결과와 함께 남깁니다. 묶인 copyleft
   라이브러리의 API를 노출하는 것이 주된 목적인 휠(얇은 바인딩)은 OpenPhysics가 그 라이브러리에
   직접 의존하는 것으로 보고 검토합니다. OpenPhysics와 같은 프로세스에 로드되는 묶인 라이브러리는
   순수 GPL일 수 없습니다. 그 안의 GPL 코드는 런타임 예외(GCC 예외)나 다른 라이선스
   선택지(FreeType의 FTL)가 있어야 합니다. GPL 라이브러리를 묶을 수 있는 것은 Gmsh처럼 별도
   프로세스로 돌리는 도구뿐입니다.

서버에서 소프트웨어를 실행하는 것은 배포가 아니지만, 브라우저로 보내는 JavaScript, CSS, 글꼴,
WebAssembly는 배포입니다. Studio가 브라우저로 보내는 제3자 파일은
[브라우저로 보내는 파일](#브라우저로-보내는-파일)에 적은, 수정하지 않은 허용형 라이선스 파일과 그
라이선스 전문뿐이며 Studio 자신의 서버에서 보냅니다(CDN 없음). OpenPhysics는 제3자 바이너리를
배포하지 않습니다. 제3자 바이너리를
담은 것(컨테이너·가상 머신 이미지, 설치본, frozen 앱, wheelhouse나 휠 미러, 브라우저 기반
Python 사이트, 고객 납품물)을 배포하기 전에는 재배포 체크리스트와 법률 검토가 필요합니다.
라이선스 전문과 고지, LGPL·GPL 구성 요소의 대응 소스나 서면 제공 약속, 바꿔 끼울 수 있는 LGPL
라이브러리, 수정과 디버깅용 역설계를 허용하는 이용 조건을 갖춰야 합니다.

## Python 배포판

버전 범위는 패키지 요구 조건입니다. CI의 정확한 버전은
`tools/requirements-py312-linux.txt`(Linux)와
`tools/requirements-py312-windows-thermal.txt`(설치 플랫폼 검사)에 고정합니다.

### Runtime

| 배포판 | 요구하는 패키지(범위) | SPDX | 비고 |
|---|---|---|---|
| `numpy` | openphysics 외 전부(`>=1.26`) | BSD-3-Clause AND 0BSD AND MIT AND Zlib AND CC0-1.0(2.6.0은 libdivide가 빠져 Zlib 없이 선언) | 휠에 OpenBLAS와 GCC 런타임 라이브러리가 들어 있고, 그 가운데 libquadmath는 LGPL-2.1-or-later(GCC 예외 대상 아님). Linux와 macOS 14 미만에서는 별도 공유 라이브러리, macOS 14 이상에서는 없음(Apple Accelerate 사용), Windows에서는 GCC 런타임이 정적으로 링크된 OpenBLAS DLL과 `msvcp140.dll`. [묶인 구성 요소](#묶인-구성-요소) 참고 |
| `scipy` | galerkin, galerkin-refsol, meshine, physmat, simcase(`>=1.11.2`) | BSD-3-Clause | 휠에 libquadmath(LGPL-2.1-or-later)를 포함한 GCC 런타임 라이브러리가 Linux와 모든 macOS에서 공유 라이브러리로 들어 있고, macOS 14 이상을 빼면 OpenBLAS도 들어 있음. Windows에서는 GCC 런타임이 OpenBLAS DLL과 확장 모듈 하나에 정적으로 들어 있음. Qhull은 정적 링크. [묶인 구성 요소](#묶인-구성-요소) 참고 |
| `shapely` | simcase, sipi(`>=2.0.2`) | BSD-3-Clause | 휠에 GEOS(LGPL-2.1)가 Linux·macOS·Windows 모두 별도 공유 라이브러리로 들어 있고 shapely 자신의 확장 모듈이 동적으로 로드함. Windows 휠에는 `msvcp140.dll`도 있음. OpenPhysics는 shapely의 Python API만 부르고 어느 것도 재배포하지 않음. [묶인 구성 요소](#묶인-구성-요소) 참고 |
| `matplotlib` | simcase와 그림 extra(`>=3.8`) | LicenseRef-Matplotlib | PSF 기반 허용형 라이선스. 확장 모듈에 FreeType(FTL OR GPL-2.0-or-later, FTL로 사용), HarfBuzz, libraqm, SheenBidi, Qhull이 정적으로 들어 있고, 데이터 파일에 OFL-1.1·BaKoMa·Bitstream Vera 조건의 글꼴이 있음 |
| `contourpy`, `cycler`, `kiwisolver` | matplotlib | BSD-3-Clause | |
| `fonttools`, `pyparsing`, `six` | matplotlib | MIT | |
| `pillow` | matplotlib | MIT-CMU | 허용형 조건의 이미지·글꼴·압축 라이브러리를 포함함(FreeType: FTL OR GPL-2.0-or-later, FTL로 사용). Linux·macOS에서는 공유 라이브러리, Windows에서는 정적 링크 |
| `packaging` | matplotlib | Apache-2.0 OR BSD-2-Clause | |
| `python-dateutil` | matplotlib | Apache-2.0 AND BSD-3-Clause | 4.0.0부터 메타데이터는 BSD-3-Clause만 적지만 LICENSE 파일은 여전히 두 라이선스를 모두 부여하므로 목록은 둘 다 유지(`metadata_spdx`) |
| `tzdata` | python-dateutil(4.0.0부터) | Apache-2.0 | 시간대 데이터 파일만 |
| `array-api-compat` | galerkin(`>=1.15`) | MIT | 순수 Python. 같은 구현이 NumPy·JAX·PyTorch 배열에서 돌게 함(`galerkin.core.backend`) |

### 선택 extra

| 배포판 | Extra | SPDX |
|---|---|---|
| `fastapi` | `simcase[studio]`(`>=0.109.1`) | MIT |
| `uvicorn` | `simcase[studio]`(`>=0.20`) | BSD-3-Clause |
| `galerkin[amg]`(따라서 `pyamg`) | `simcase[studio]`, Linux aarch64, Windows ARM64, Python 3.15는 제외(PyAMG 휠 없음) | MIT(`pyamg`) |
| `starlette`, `idna` | fastapi | BSD-3-Clause |
| `click` | uvicorn | BSD-3-Clause |
| `pydantic`, `pydantic-core`, `annotated-types`, `annotated-doc`, `typing-inspection`, `anyio`, `h11` | fastapi, uvicorn | MIT |
| `typing-extensions` | fastapi, pydantic | PSF-2.0 |
| `opentelemetry-api` | fastapi | Apache-2.0 |
| `pyyaml` | `physmat[rii]` | MIT |
| `meshio` | `simcase[export]`(`>=5.3,<6`) | MIT |
| `rich`, `markdown-it-py`, `mdurl` (and `pygments`, BSD-2-Clause) | meshio | MIT |
| `mcp` | `simcase[mcp]`(`>=2.3,<3`) | MIT |
| `mcp-types`, `jsonschema`, `pyjwt` | mcp | MIT |
| `httpx2` | mcp | BSD-3-Clause AND MIT(httpx-sse에서 가져온 `httpx2/_sse.py`. 2.18.4 전의 메타데이터는 BSD-3-Clause만 선언) |
| `sse-starlette` | mcp | BSD-3-Clause |
| `python-multipart` | mcp | Apache-2.0 |
| `httpcore2` | httpx2 | BSD-3-Clause |
| `truststore` | httpx2 | MIT |
| `referencing`, `jsonschema-specifications`, `attrs` | jsonschema | MIT |
| `rpds-py` | referencing | MIT |
| `cryptography` | pyjwt (`crypto`) | Apache-2.0 OR BSD-3-Clause |
| `cffi` (MIT-0), `pycparser` (BSD-3-Clause) | cryptography | [CI 도구](#ci-도구) 참고 |
| `pywin32` | mcp, Windows에서만 | BSD-3-Clause AND Python-2.0 AND MIT(메타데이터: PSF). 묶인 구성 요소는 아래 |
| `jax`, `jaxlib` | `galerkin[jax]`(`>=0.12.0.1`) | Apache-2.0 |
| `ml-dtypes` | jax | Apache-2.0 |
| `opt-einsum` | jax | MIT |
| `torch` | `galerkin[torch]`(`>=2.14.1`) | Apache-2.0 AND Apache-2.0 WITH LLVM-exception AND BSD-2-Clause AND BSD-3-Clause AND BSL-1.0 AND ISC AND MIT AND Zlib(2.15.0 기준. 고정한 2.14.1은 ISC와 Zlib 없이 선언) |
| `filelock` | torch | MIT |
| `networkx`, `jinja2`, `fsspec` | torch | BSD-3-Clause |
| `markupsafe` | jinja2 | BSD-3-Clause |
| `sympy`, `mpmath` | torch | [시험](#시험) 참고 |
| `pyamg` | `galerkin[amg]`(`>=5.4.1,<6`) | MIT | 정상 3D 열 반복과 정적 3D 탄성 반복의 AMG 전처리(`preconditioner="amg"`), 그리고 3D 정자기·와전류 반복의 평활 집합 V-cycle(`solver="hx-pcg"`). 휠은 Linux x86_64, macOS, Windows x86_64만 있음. 휠에 라이선스 파일이 없음(아래 원문) |

`pydantic-core`는 MIT, Apache-2.0, Unlicense OR MIT, Unicode-3.0(icu_normalizer) 조건의 Rust
crate를 정적으로 링크하며, 휠에는 자기 MIT 라이선스만 들어 있습니다. `pyyaml`은 libyaml(MIT)을
정적으로 포함합니다.

`simcase[mcp]`는 [simcase MCP 서버](packages/simcase/mcp_server.md)의 의존성입니다. 이 SDK는 stdio 서버가 쓰지 않는 HTTP 묶음
(`httpx2`, `sse-starlette`, `pyjwt`, 위 Studio 행의 `starlette`, `uvicorn`)도 함께 설치합니다.
CI는 `mcp` 2.3.0을 고정하고 검증 핀과 함께 설치합니다. Linux 작업(소스 시험과 설치된 휠 시험)과, MCP 서버 시험을 따로도
돌리는 report-only Platform tests의 macOS·Windows 작업입니다. Windows에서는 핀이 `pywin32` 312(`mcp`가 요구)와
`pywin32-ctypes` 0.2.3(`keyring`이 요구)을 더합니다. `pywin32`는 311·312 휠을 손으로 검토해 목록에 넣었고, 라이선스 검사는
Platform tests의 report-only 라이선스 단계에서만 그것을 봅니다. 그 휠에는 OpenPhysics도 MCP SDK도
가져오지 않는 순수 Python 패키지 `adodbapi`(LGPL-2.1-or-later)도 들어 있습니다.

CI는 `torch`의 CPU 빌드를 `download.pytorch.org/whl/cpu`에서 설치하고, 묶인 라이브러리도 그 휠
기준으로 기록합니다. Linux의 PyPI `torch` 휠은 대신 NVIDIA CUDA 패키지(`cuda-toolkit`,
`nvidia-*-cu13`)를 요구합니다. 이것은 torch 자신의 의존성이며 CI가 설치하지도, 여기 적지도 않습니다.


`pyamg` 휠(5.4.1)에는 라이선스 파일이 없어, sdist의 `LICENSE.txt`에 있는 MIT 원문을 아래에 옮깁니다.
네이티브 파일은 PyAMG 자체 확장 모듈(`pyamg/amg_core`)이며 시스템 C++ 런타임에 링크됩니다.
Linux x86_64, macOS, Windows x86_64에서 다른 공유 라이브러리는 묶여 있지 않습니다. Linux aarch64,
Windows ARM64, Python 3.15용 휠은 없어 `galerkin[amg]`는 소스에서 빌드해야 하며, 그곳에서도 기본 전처리는 그대로 쓸 수 있습니다.

```text
The MIT License (MIT)

Copyright (c) 2008-2015 PyAMG Developers

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### 시험

| 배포판 | 경로 | SPDX | 비고 |
|---|---|---|---|
| `pytest`, `iniconfig`, `pluggy` | `test` extra | MIT | |
| `pygments` | pytest | BSD-2-Clause | |
| `colorama` | pytest, click(Windows만) | BSD-3-Clause | |
| `httpx`, `httpcore` | `simcase[test]` | BSD-3-Clause | |
| `certifi` | httpx, requests | MPL-2.0 | CA 묶음을 수정 없이 사용(certifi의 묶음 자체가 Mozilla 묶음에서 파생된 것). 시험·도구 전용 |
| `scikit-rf` | `sipi[test]` (`==2.2.0`) | BSD-3-Clause | 네트워크·Touchstone 독립 검증 전용. wheel/sdist에 LICENSE.txt가 없어 정확 v2.2.0 tag 본문 확인. 배포·런타임 의존성 아님 |
| `pandas` | scikit-rf, CI 3.0.3 | BSD-3-Clause | 시험 전용, 정확 sdist 라이선스 및 vendored 허용형 고지 확인; 배포하지 않음 |
| `scikit-fem` | `galerkin[crosscheck]`(`>=12,<13`) | BSD-3-Clause | [솔버 비교](reference-comparisons.md)용 레퍼런스 도구. 순수 Python이며 numpy와 scipy만 필요 |
| `symfem` | `galerkin[crosscheck]`(`==2025.12.0`) | MIT | [요소 비교](reference-comparisons.md#요소-정의)용 정확한 요소 정의. 순수 Python. 휠 메타데이터에 라이선스 필드가 없고 MIT 본문이 라이선스 파일로 들어 있음 |
| `sympy` | symfem | BSD-3-Clause AND MIT | 순수 Python. 메타데이터는 BSD라고만 적고, 라이선스 파일에 Diofant·multipledispatch·PyDy(BSD-3-Clause)와 latex2sympy(MIT)에서 온 코드가 추가로 적혀 있음 |
| `mpmath` | sympy | BSD-3-Clause | 순수 Python |
| `appdirs` | symfem | MIT | 순수 Python |
| `wavebit` | CI 고정(`==0.0.6`). 이 저장소 어느 패키지의 요구 사항도 extra도 아님 | Apache-2.0 AND MIT | FieldAlgo의 RCWA·FDTD 엔진으로, 별도 배포판입니다. `simcase.geometry_wavebit`이 [`rcwa_stack`](packages/simcase/geometry_wavebit.md)을 호출할 때만 불러오고, 그 시험이 이것으로 실행됩니다. 순수 Python이며 numpy, scipy, array-api-compat이 필요합니다. MIT 부분은 휠 안의 `LICENSE.meent`, `LICENSE.fmmax`, `NOTICE`에 적혀 있습니다 |

자체 패키지의 test extra는 `galerkin-refsol`, `meshine`, `gmshio`도 요구합니다. 모두 이
저장소의 Apache-2.0 패키지입니다.

### CI 도구

| 배포판 | 용도 | SPDX |
|---|---|---|
| `build`, `pyproject-hooks`, `wheel`, `setuptools`, `pip` | 배포판 빌드·설치 | MIT |
| `maturin` | meshloom 컴파일 커널 빌드, 배포하지 않음 | MIT OR Apache-2.0 |
| `uv` | 소스 시험의 고정된 환경 설치, 별도 폴더에서 실행, 배포하지 않음 | MIT OR Apache-2.0 |
| `twine`, `id`, `readme-renderer`, `requests`, `requests-toolbelt`, `rfc3986` | `twine check --strict` | Apache-2.0 |
| `docutils` | twine의 README 렌더링 | LicenseRef-Public-Domain AND BSD-2-Clause AND 0BSD(GPL 분류자는 휠에 없는 파일을 가리킴) |
| `nh3`, `rich`, `markdown-it-py`, `mdurl`, `keyring`, `jaraco-classes`, `jaraco-context`, `jaraco-functools`, `more-itertools`, `jeepney`, `urllib3`, `charset-normalizer` | twine 의존성 | MIT |
| `cffi` | cryptography | MIT-0 |
| `cryptography` | secretstorage | Apache-2.0 OR BSD-3-Clause |
| `secretstorage`, `pycparser` | keyring, cffi | BSD-3-Clause |
| `pywin32-ctypes` | keyring(Windows에서만) | BSD-3-Clause |

pip는 certifi의 CA 묶음(MPL-2.0) 사본을 자기 안에 넣어 두고 수정 없이 씁니다. pip와
setuptools는 Windows 런처 실행 파일도 담고, cryptography·cffi·nh3는 네이티브 코드(OpenSSL,
libffi, MPL-2.0 두 개를 포함한 Rust crate)를 정적으로 링크합니다. [묶인 구성 요소](#묶인-구성-요소)
참고. `uv` 실행 파일은 Rust crate를 정적으로 링크하며, 휠의 SBOM에 따르면 그 가운데 넷이 MPL-2.0입니다(하나는 LGPL-3.0-or-later로
고를 수도 있음).

## 묶인 구성 요소

CI에 고정한 제3자 휠이 자기 안에 넣어 배포하는 것입니다(정책 3층). 조사 기준:
`tools/requirements-py312-linux.txt`에 고정한 버전의 CPython 3.12 휠, CI가 시험하는 플랫폼(manylinux
x86_64, macOS 14 arm64, Windows amd64)이고 runtime·optional·시험·도구 휠을 모두 봤습니다. Linux
작업에서만 설치하는 도구 휠(cryptography, cffi, nh3)은 manylinux x86_64에서만 확인했습니다.
macOS 14 미만용 numpy·scipy 휠과 numpy·scipy·shapely·matplotlib·pillow의 macOS x86_64 휠도 목록을
확인했습니다. 정적 링크 여부는 Linux, macOS arm64, Windows 바이너리를 실행하지 않고 읽어
확인했습니다. 확장 모듈에 함께 컴파일된 헤더 전용 라이브러리와 컴파일러 지원 코드(contourpy·
matplotlib의 pybind11, fonttools·charset-normalizer의 Cython·mypyc 출력)는 목록에 넣지 않았습니다.
다른 플랫폼, Python 버전, 패키지 버전의 휠은 다를 수 있습니다.

조사하지 않은 것: Linux aarch64, musllinux, Windows arm64, 32비트 Windows(win32), CPython 3.12 외
버전, 선언한 범위 안의 고정 버전 외 버전. 패키지는 상한 없이 Python 3.12 이상을 요구합니다. 고정한
numpy·scipy·shapely는 cp313부터 cp315까지의 휠도 올립니다.

| 휠 | 구성 요소 | 라이선스(SPDX) | 플랫폼과 링크 방식 |
|---|---|---|---|
| `numpy` | OpenBLAS(LAPACK 포함) | BSD-3-Clause, BSD-3-Clause-Open-MPI | Linux(`numpy.libs/`)와 macOS 14 미만(`numpy/.dylibs/`)은 공유 라이브러리, Windows는 DLL(`numpy.libs/`). macOS 14 이상은 Apple Accelerate를 써서 들어 있지 않음 |
| | GCC 런타임: libgfortran, macOS에서는 libgcc_s도 | GPL-3.0-or-later WITH GCC-exception-3.1 | Linux와 macOS 14 미만은 공유 라이브러리이고, 2.6.0부터는 OpenBLAS에 정적으로 링크. Windows는 휠 고지대로 OpenBLAS DLL에 정적으로 링크 |
| | libquadmath | LGPL-2.1-or-later. GCC 예외 대상 아님 | 2.5.4까지 Linux와 macOS 14 미만은 공유 라이브러리이고, 2.6.0의 고지에는 없음. 휠 고지는 라이선스 이름과 URL만 적고 LGPL 전문은 없음. Windows에서는 strip된 DLL에서 찾지 못했으나 확정할 수 없음 |
| | winpthreads | MIT AND BSD-3-Clause | Windows: OpenBLAS DLL에 정적으로 링크. 휠 고지에 없음 |
| | Microsoft C++ 런타임 `msvcp140.dll` | Microsoft 재배포 조건 | Windows: 별도 DLL. 2.6.0 전의 휠에는 고지 없음 |
| `scipy` | OpenBLAS(LAPACK 포함) | BSD-3-Clause, BSD-3-Clause-Open-MPI | Linux(`scipy.libs/`)와 macOS 14 미만(`scipy/.dylibs/`)은 공유 라이브러리, Windows는 DLL. macOS 14 이상은 들어 있지 않음(Apple Accelerate) |
| | GCC 런타임: libgfortran, macOS에서는 libgcc_s도 | GPL-3.0-or-later WITH GCC-exception-3.1 | Linux(libgfortran 빌드 두 개)와 모든 macOS는 공유 라이브러리. Windows는 OpenBLAS DLL과 확장 모듈 `scipy/odr/__odrpack`에 정적으로 링크. 고지는 DLL만 언급 |
| | libquadmath | LGPL-2.1-or-later | Linux(사본 두 개)와 모든 macOS는 공유 라이브러리. Windows는 `scipy/odr/__odrpack`에 정적으로 들어 있을 가능성이 높음(바이트 일치, 심볼로 확인하지는 못함). 고지에 없음 |
| | winpthreads | MIT AND BSD-3-Clause | Windows: OpenBLAS DLL과 여러 확장 모듈에 정적으로 링크 |
| | Qhull | Qhull | 모든 플랫폼: `scipy/spatial`에 정적으로 링크 |
| `shapely` | GEOS | LGPL-2.1(고지에 "or later" 선택지가 적혀 있지 않음) | Linux(`shapely.libs/`), macOS(`shapely/.dylibs/`), Windows(`shapely.libs/`) 모두 별도 공유 라이브러리 `geos`·`geos_c`이고 shapely 확장 모듈이 로드함. shapely가 상류 릴리스를 패치 없이 빌드하며, 휠 정리 도구가 파일 이름과 라이브러리 경로를 바꿈. `LICENSE_GEOS`에 LGPL-2.1 전문은 있으나 GEOS 저작권 줄은 없음 |
| | `msvcp140.dll` | Microsoft 재배포 조건 | Windows: 별도 DLL, 고지는 `LICENSE_win32` |
| `matplotlib` | FreeType | FTL OR GPL-2.0-or-later. FTL로 사용 | 모든 플랫폼: `ft2font`에 정적으로 링크 |
| | HarfBuzz, libraqm, SheenBidi | MIT-Modern-Variant, MIT, Apache-2.0 | 모든 플랫폼: `ft2font`에 정적으로 링크 |
| | Qhull | Qhull | 모든 플랫폼: `_qhull`에 정적으로 링크 |
| | 글꼴과 글꼴 메트릭 | OFL-1.1(STIX, Last Resort), BaKoMa Fonts Licence, Bitstream Vera 조건(DejaVu), Adobe 조건(AFM 파일) | 데이터 파일 |
| `pillow` | libjpeg-turbo, libpng, libtiff, libwebp(sharpyuv·mux·demux 포함), OpenJPEG, Little CMS, libavif(aom·dav1d·libyuv 포함), Brotli, liblzma, zstd(Linux) 또는 zlib-ng(macOS), FreeType, HarfBuzz, libxcb, libXau | 휠 고지에 따르면 허용형. FreeType은 FTL OR GPL-2.0-or-later이고 FTL로 사용 | Linux(`pillow.libs/`)와 macOS(`PIL/.dylibs/`)는 공유 라이브러리 18개, Windows는 정적 링크. xz 항목의 LGPL·GPL 문구는 들어 있지 않은 명령줄 도구에 해당함. 묶인 liblzma(xz 5.8.4)는 상류 기준 0BSD이고, 고지에는 예전 public domain 문구가 남아 있음. FriBiDi(LGPL)는 들어 있지 않고, 시스템에 있을 때만 Pillow가 실행 중에 로드함 |
| `pydantic-core` | Rust crate(pyo3, regex, serde_json, icu_normalizer 등) | MIT, Apache-2.0, Unlicense OR MIT, Unicode-3.0 | 정적 링크. 휠에는 pydantic-core 자신의 라이선스만 있음 |
| `rpds-py` | Rust crate(rpds, archery, pyo3, triomphe 등) | MIT, MIT OR Apache-2.0 | 정적 링크. 휠에는 rpds-py 자신의 라이선스와 SBOM만 있음 |
| `pywin32` | 자체 DLL(`pythoncom3*.dll`, `pywintypes3*.dll`, `perfmondata.dll`) | BSD-3-Clause | Windows에서만. 확장 모듈이 불러오는 별도 DLL |
| `pywin32` | `PyISAPI_loader.dll`(IIS용 ISAPI 로더) | LicenseRef-pywin32-isapi | Windows에서만. 저작권 Blackdog Software, 별도 라이선스 문서 없음. OpenPhysics는 불러오지 않음 |
| `pywin32` | Scintilla(`scintilla.dll`) | LicenseRef-Scintilla(HPND 형식 고지) | Windows에서만. Pythonwin 편집기. 고지는 312에 있고 311에는 없음 |
| `pywin32` | Microsoft MFC 런타임(`mfc140u.dll`) | LicenseRef-MSVC-Redistributable | Windows에서만. 311 휠에만 있음. Pythonwin이 불러옴 |
| `pywin32` | MAPIStubLibrary | MIT | Windows에서만. mapi 확장 모듈에 정적 링크 |
| `pywin32` | `adodbapi`(순수 Python) | LGPL-2.1-or-later | Windows에서만. OpenPhysics도 MCP SDK도 가져오지 않음 |
| `pyyaml` | libyaml | MIT | `_yaml`에 정적으로 링크 |
| `pip` | certifi CA 묶음 | MPL-2.0 | 함께 넣어 둔 데이터 파일, 수정 없이 사용 |
| | Windows 런처 실행 파일(`pip/_vendor/distlib/t*.exe`, `w*.exe`) | BSD-2-Clause(distlib `PC/launcher.c`) | 모든 OS에 설치되고 Windows에서만 실행됨. C 런타임 DLL을 import하지 않음. 휠에는 distlib의 PSF-2.0 라이선스 문서만 있고 런처의 BSD 고지는 없음 |
| `setuptools` | Windows 런처 실행 파일(`setuptools/cli*.exe`, `gui*.exe`) | MIT(setuptools `launcher.c`) | 모든 OS에 설치되고 Windows에서만 실행됨. Microsoft C 런타임(`VCRUNTIME140.dll`, Universal CRT)은 시스템 것을 로드함 |
| `cryptography` | OpenSSL 4.0.3 | Apache-2.0 | Linux 작업에서만 설치: `_rust` 확장 모듈에 정적으로 링크(휠 SBOM에 `no-shared` 빌드로 기록) |
| `jaxlib` | BoringSSL, gRPC, Abseil, Protocol Buffers, Eigen, LLVM, oneDNN 등 `LICENSE.txt`가 옮겨 적은 구성 요소 | jaxlib 자체 모듈은 Apache-2.0. 정적으로 들어 있는 구성 요소는 각자의 허용형 조건이고 Eigen은 MPL-2.0(파일 단위 약한 copyleft, jaxlib 배포자가 컴파일해 배포) | Linux 작업에서만(`galerkin[jax]`): jaxlib 자체 모듈(`jaxlib/*.so`, `cpu/`·`mlir/_mlir_libs/` 포함)에 정적으로 링크. 따로 빌드한 제3자 라이브러리 없음. jaxlib 0.12.0.1에서 확인 |
| `torch` | `dist-info/licenses/third_party/`가 옮겨 적은 제3자 코드, GNU libgomp, 2.15.0부터 GNU libgfortran | torch가 선언한 식. libgomp와 libgfortran은 GPL-3.0-or-later WITH GCC-exception-3.1 | Linux 작업에서만(`galerkin[torch]`, CPU 휠): torch 자체 `torch/lib/lib*.so`에 정적으로, libgomp와 libgfortran은 별도 공유 라이브러리. torch 2.14.1+cpu와 2.15.0+cpu에서 확인(`torch/lib/`: torch 자체 라이브러리, 그중 4개는 시험·예제용, `libgomp.so.1`, 2.15.0부터 `libgfortran.so.5`). `libgfortran.so.5`를 의존성으로 적은 torch 라이브러리는 없고, 휠에는 그 고지가 없으며, 그것이 필요로 하는 `libquadmath.so.0`은 들어 있지 않음 |
| | Rust crate(pyo3, asn1, openssl 바인딩 등) | 대부분 MIT OR Apache-2.0. BSD-3-Clause, Unicode-3.0(unicode-ident), Apache-2.0 OR GPL-2.0-only(self_cell, Apache-2.0로 사용)도 있음 | 정적 링크. 휠의 CycloneDX SBOM에 목록이 있음 |
| `cffi` | libffi | MIT | Linux 작업에서만 설치: `_cffi_backend`에 정적으로 링크. 휠에는 cffi 자신의 MIT-0 라이선스만 있음 |
| `nh3` | Rust crate(ammonia, html5ever, ICU4X 등) | 대부분 MIT OR Apache-2.0 또는 MIT. Unicode-3.0(ICU4X), MPL-2.0(cssparser, dtoa-short) | Linux 작업에서만 설치(twine 의존성): 확장 모듈에 정적으로 링크하고 휠의 CycloneDX SBOM에 목록이 있음. MPL-2.0은 파일 단위 약한 copyleft이고, 휠을 올린 쪽이 컴파일한 그대로 씀 |
| `gmsh` | libgmsh(OpenCASCADE, FLTK 등 포함) | GPL-2.0-or-later, Gmsh 예외 포함 | 환경의 `lib/` 디렉터리에 설치되는 공유 라이브러리. 별도 `gmsh` 프로세스 안에서 Gmsh 자신의 Python 모듈만 로드함([외부 프로그램](#외부-프로그램) 참고) |

위에 적은 상류 고지의 빈틈(LGPL 전문 없는 libquadmath, numpy `msvcp140.dll`과 winpthreads의
고지 없음, scipy Windows 확장 모듈 안의 정적 GCC 런타임·libquadmath, GEOS 저작권 줄 없음, cffi의
libffi 고지 없음, pip 런처의 BSD 고지 없음)은 OpenPhysics가 이 휠들을 재배포하지 않는 동안에는
OpenPhysics의 의무를 만들지 않습니다. 이 휠들을 재배포하는 쪽에는 중요합니다.

고정 버전이 바뀔 때, CI에 플랫폼·휠 태그·Python 버전이 추가될 때, 의존성이 추가될 때, 패키지에
컴파일된 코드가 생길 때, OpenPhysics 코드가 묶인 라이브러리를 직접 로드하려 할 때는 이 절을 CI
세 플랫폼에서 다시 확인합니다.

## 브라우저로 보내는 파일

자체 패키지가 담아 배포하고 Studio가 브라우저로 보내는 제3자 파일입니다. 배포된 패키지에서
바이트 그대로 복사하며, 고치거나 OpenPhysics 코드와 한 파일로 합치지 않고, upstream 라이선스
전문과 함께 버전이 붙은 자기 폴더에 둡니다. Studio는 기록된 이름만
`/vendor/<name>-<version>/<file>`에서 자기 origin으로, `Cache-Control: no-store`와
`X-Content-Type-Options: nosniff`를 붙여 보냅니다. 페이지 정책은 그대로 `script-src 'self'`이고
CDN도 import map도 쓰지 않습니다. Git은 이 폴더를 줄바꿈 변환 없이 저장하므로(`.gitattributes`)
어느 OS에서나 해시가 같습니다.

| 이름 | 버전 | 라이선스 | 파일(`simcase/studio/static/vendor/three-0.186.1/` 안)과 SHA-256 | 출처 | 상태 |
|---|---|---|---|---|---|
| `three` (three.js) | 0.186.1 | MIT | `three.module.js`(662,772바이트) `9052042d676cb0fdc1ddfefe193053f34b7ac0513a616fdac4535d49987812ea`; `three.core.js`(1,458,113바이트) `9edde002b066a9a05676a6127f67735b62baf399bdea529f2f7e31657da769e6`; `LICENSE`(1,081바이트) `8b378ebe60e2fe500158cb0ac71cb5e8b7d92953c2abcc63a0eb90499653b5bc` | npm 레지스트리 tarball <https://registry.npmjs.org/three/-/three-0.186.1.tgz>(`build/three.module.js`, `build/three.core.js`, `LICENSE`), 프로젝트 <https://github.com/mrdoob/three.js> | 수정 없음 |

`three.module.js`는 `./three.core.js`만 import합니다. `OrbitControls` 같은 부가 모듈은 bare
specifier `three`를 import하므로 import map이 필요해 함께 넣지 않았고, Studio가 자체 조작
코드를 씁니다. MIT 고지는 저장소 [NOTICE](../../../../NOTICE)와 wheel에 담기는
[simcase NOTICE](../../../../packages/simcase/NOTICE)에 있습니다. `tools/check_licenses.py`가 이
폴더를 목록의 `browser_served` 기록과 대조하고, `tests/simcase/test_studio_vendor_three.py`가
Studio가 보내는 바이트를 확인합니다(검사 W16).
`tools/studio_browser/studio_vendor_three_browser.mjs`(로컬, Playwright 필요, CI 밖)는 Studio
페이지에서 `three.module.js`를 읽어 상자 하나를 그리고, 받은 파일의 해시와 그 페이지가 다른
origin에 요청하지 않았음을 확인합니다.

파일을 더 넣을 때: 배포된 패키지에서 가져와 출처·크기·SHA-256을 `browser_served`에 기록하고,
그 배포판의 package data, Studio의 명시적 경로, 이 문서와 영어 원문의 행, 두 NOTICE 파일의 고지를
추가합니다. 허용형 라이선스나 자기 파일에만 있는 MPL-2.0만 받으며, 파일은 수정하지 않습니다.

## 소스에서 빌드하는 실행 파일

선택 기능인 Studio CAD 작업기(`openphysics-cad-worker`)는 자기 배포판이며 플랫폼 휠(sdist 없음)로 릴리스하고,
`pip install "openphysics[cad]"`가 설치합니다. 다른 OpenPhysics 배포판에는 들어 있지 않습니다. `tools/studio_cad/build.py`가 그 스크립트가
고정한 커밋의 깨끗한 SolidCraft 체크아웃에서 빌드하고([워크스페이스](packages/simcase/workspace.md#치수-스케치-cad-문서)),
`tools/studio_cad/build_wheel.py`가 이 고지와 함께 휠로 묶습니다. 릴리스 워크플로가 그 휠을 다섯 플랫폼에서 만듭니다.
라이선스 검사는 그것을 실행 파일을 담은 유일한 자체 배포판으로 다룹니다(`tools/third_party_licenses.json`,
`first_party_compiled`).

실행 파일은 아래 구성 요소를 정적으로 링크하고, 동적으로는 시스템의 C 런타임만 씁니다. 제3자의
C·C++ 소스는 들어 있지 않습니다.

모든 라이선스 전문을 포함한 고지는
[`tools/studio_cad/THIRD_PARTY_NOTICES`](../../../../tools/studio_cad/THIRD_PARTY_NOTICES)에 있습니다.
- `tools/studio_cad/build_worker_notices.py`가 고정된 SolidCraft의 Cargo 메타데이터와 툴체인의 표준
  라이브러리에서 이 파일을 씁니다. 허용 라이선스를 고를 수 없는 구성 요소가 있으면 거부합니다.
- `cad-worker` 작업이 다시 빌드할 때마다 이 파일을 검사합니다.
- `build.py`는 실행 파일 옆에 사본(`<실행 파일>.notices.txt`)을 두고, `openphysics-cad-worker --notices`는
  그 내용을 출력합니다.
- 같은 스크립트가 같은 구성 요소의 CycloneDX 1.5 SBOM
  [`tools/studio_cad/openphysics-cad-worker.cyclonedx.json`](../../../../tools/studio_cad/openphysics-cad-worker.cyclonedx.json)도
  씁니다. 링크되는 모든 크레이트(Cargo.lock의 SHA-256 포함), SolidCraft와 solidcore 크레이트, 툴체인 버전의 표준
  라이브러리를 담습니다. 시각·일련번호·로컬 경로가 없어 같은 고정과 툴체인이면 바이트가 같고, `cad-worker`
  작업이 고지와 함께 검사합니다. 휠은 이것을 `.dist-info/sboms`에 담고,
  `check_distributions.check_cad_worker_wheel`은 이것이 고지의 구성 요소를 같은 라이선스로 정확히 나열할 것을
  요구합니다.

| 구성 요소 | 라이선스 | 쓰는 방식 |
|---|---|---|
| SolidCraft v0.55.0(`solidcraft-sketch`, `solidcraft-kernel`과 이들이 쓰는 SolidCraft 크레이트), [tangency-labs/solidcraft](https://github.com/tangency-labs/solidcraft) | MIT OR Apache-2.0 | 스케치 풀이기와 형상 커널 API. 정적으로 링크함. NOTICE와 ATTRIBUTION.md를 고지에 그대로 옮김 |
| solidcore(SolidCraft에 포함: `solidcore`, `solidcore-*`, `cad-values`). NVIDIA USD BRep의 SMLib·SM_API 구성 요소를 Rust로 옮긴 것 | Apache-2.0 | B-rep 모델링 커널. 정적으로 링크함. USD BRep 고지(Copyright (c) 2020-2026 NVIDIA CORPORATION & AFFILIATES)를 담은 NOTICE와 ATTRIBUTION.md를 고지에 원문 그대로 옮김 |
| SolidCraft가 의존하는 Rust 크레이트(고정 커밋의 Cargo.lock) | 대부분 MIT OR Apache-2.0. 그 밖에 MIT, Zlib, BSD-3-Clause, Unlicense OR MIT 조건이 있으며, 각각 전문과 함께 나열함 | 정적으로 링크함. `tools/build_meshloom_notices.py`의 다섯 플랫폼에서 링크되는 모든 크레이트를 고지에 나열함 |
| 고정된 툴체인(Rust 1.99.1)의 Rust 표준 라이브러리 | MIT OR Apache-2.0(고지에 나열한 구성 요소 포함). `core`의 Unicode 데이터는 Unicode-3.0이며 전문을 실음 | 정적으로 링크함 |

## 외부 프로그램

| 프로그램 | 라이선스 | 쓰는 방식 |
|---|---|---|
| Gmsh(`gmshio[gmsh]`와 CI의 pip 배포판 `gmsh`, 또는 사용자가 설치한 [`gmsh`](https://gmsh.info) 실행 파일) | GPL-2.0-or-later. Gmsh를 Netgen, METIS, OpenCASCADE, ParaView와 결합하도록 허용하는 예외 포함(Gmsh `LICENSE.txt`) | `gmshio`가 `.geo` 스크립트를 쓰고 `gmsh`를 별도 프로세스로 실행한 뒤, 공개된 형식 설명으로 새로 작성한 파서로 `.msh` 파일을 읽음. pip 배포판의 `gmsh` 명령은 그 별도 프로세스 안에서 Gmsh 자신의 Python 모듈과 `libgmsh`를 로드하는 실행 스크립트임. 패키지 코드는 `gmsh`를 import하지 않고(검사함) 아무것도 번들하지 않음. [gmshio NOTICE](../../../../packages/gmshio/NOTICE) 참고. `gmshio[gmsh]`는 `gmsh<5`를 요구함: 5.0.0 휠의 메타데이터는 AGPLv3+이고 `LICENSE.txt`는 예외가 넓어진 GPL-2.0-or-later로 남아 있어, 그 릴리스는 검토하지 않았음 |
| NGSolve와 Netgen(pip 배포판 `ngsolve`, `netgen-mesher`) | LGPL-2.1-only(패키지 메타데이터 기준) | [재료 공동 비교](packages/galerkin/material_cavity.md#레퍼런스-도구-비교)의 레퍼런스 도구. PyPI 휠로 별도 환경에 설치하고 별도 프로세스로 실행함. 의존성이 아니고 이 저장소의 CI가 설치하지 않음. 수치 결과만 보고하고 코드는 복사하지 않음. 그 휠은 `netgen-occt`(분류자 기준 LGPL)와 macOS 외에서 `ngsolve-openblas`(BSD-3-Clause)도 설치함 |
| cadquery-ocp 8.0.1.1.0을 통한 OCCT 8.0.1(PyPI 휠, `cadquery-ocp-proxy`와 `vtk` 9.6.2 포함) | Apache-2.0(OCP 바인딩) AND LGPL-2.1-only WITH OCCT-exception-1.0(함께 든 OCCT 라이브러리); vtk BSD-3-Clause | [CAD 부품 수용 기준](packages/simcase/cad_part_acceptance.md#독립-값)의 외부 STEP 사례를 위한 레퍼런스 도구: `studies/cad_part_reference_values.py`가 uv로 별도 환경에 설치해 별도 프로세스로 실행함. 의존성이 아니고 이 저장소의 CI가 설치하지 않음. 수치만 `tests/simcase/reference_values/occt/`에 저장하고, OCCT 소스는 읽지 않으며 코드를 복사하지 않음 |
| modesolver 3.0.2(git `6f54c5e`, PyPI 배포 없음) | MIT | [SOI strip 비교](reference-comparisons.md#저장값-비교)의 레퍼런스 도구. git 커밋에서 별도 환경에 설치함. 의존성이 아니고 이 저장소의 CI가 설치하지 않음. 수치 결과만 `tests/simcase/reference_values/modesolver/`에 저장하고 코드는 복사하지 않음 |
| EMpy 2.2.3(PyPI 배포판 `ElectroMagneticPython`; PyPI의 `EMpy` 프로젝트는 무관한 도구) | MIT | SOI strip과 정사각형 코어의 모드 TE 비율과 n_eff 레퍼런스 도구(`tests/simcase/test_reference_empy_modes.py`). 생성기가 해시 고정 PyPI 휠(`tests/simcase/reference_values/empy/requirements.txt`)로 별도 환경에 설치함. 의존성이 아니고 이 저장소의 CI가 설치하지 않음. 수치 결과만 `tests/simcase/reference_values/empy/`에 저장하고 코드는 복사하지 않음 |
| basix 0.11.0(PyPI 배포 `fenics-basix`; PyPI의 `basix` 프로젝트는 무관한 도구) | MIT | 2차 maxwell3d 비교의 레퍼런스 도구. 2차 Nédélec 기저표만 별도 환경에서 사용함. 의존성이 아니고 이 저장소의 CI가 설치하지 않음. 수치 결과만 `tests/galerkin/reference_values/fenics-basix/`에 저장하며 코드는 복사하지 않음 |
| magpylib 6.3.0(PyPI 배포 `magpylib`, 순수 Python 휠) | BSD-3-Clause | 균일 자화 직육면체와 축 방향 자화 원기둥 닫힌 꼴 장의 레퍼런스 도구. 필수 의존(matplotlib, plotly 등)과 함께 별도 환경에 설치함(원기둥 기록은 생성기가 해시 고정 PyPI 휠 `tests/refsol/reference_values/magpylib/requirements.txt`로 설치). 의존성이 아니고 이 저장소의 CI가 설치하지 않음. 수치 결과만 `tests/refsol/reference_values/magpylib/`에 저장하며 코드는 복사하지 않음 |
| pyMOR 2026.2.0(PyPI 배포 `pymor`, 순수 Python 휠) | BSD-2-Clause AND BSD-3-Clause | 축소 기저 정상 열의 레퍼런스 도구. 제품의 thermal block 연산자로 POD, 오차 추정을 갖춘 강제성 축소 기저 투영, greedy를 돌림. 필수 의존(numpy, scipy, matplotlib, cyclopts, diskcache, qtpy 등)과 함께 별도 환경에 설치함. 의존성이 아니고 이 저장소의 CI가 설치하지 않음. 수치 결과만 `tests/galerkin/reference_values/pymor/`에 저장하며 코드는 복사하지 않음 |
| miepython 3.4.0(PyPI 배포 `miepython`, 순수 Python 휠) | MIT | 완전 도체 구의 Mie 급수(진폭 S1, S2와 산란 효율) 레퍼런스 도구. 방사장 시험이 쓰는 자체 급수의 코드 대 코드 대조용. 필수 의존(numba, llvmlite, numpy, scipy)과 함께 생성기가 해시 고정 PyPI 휠 `tests/galerkin/reference_values/miepython/requirements.txt`로 별도 환경에 설치함. 의존성이 아니고 이 저장소의 CI가 설치하지 않음. 수치 결과만 `tests/galerkin/reference_values/miepython/`에 저장하며 코드는 복사하지 않음 |
| Bempp-cl 0.4.2(PyPI 배포 `bempp-cl`, 순수 Python 휠) | MIT | Helmholtz 방정식 경계요소법 레퍼런스 도구. 같은 메시와 P1 공간에서 평면파 속 강체의 표면 음압을 구해 `galerkin.acoustics3d_boundary`와 코드 대 코드로 대조함. scikit-fem의 고체와 조합해 물속에서 진동하는 탄성체를 구하고 `galerkin.vibroacoustics3d_exterior`와도 대조함. 필수 의존(numba, llvmlite, numpy, scipy, meshio와 meshio의 의존)과 함께 생성기가 해시 고정 PyPI 휠 `tests/galerkin/reference_values/bempp-cl/requirements.txt`(scikit-fem 포함: `requirements-vibrating-solid.txt`)로 별도 환경에 설치함. 의존성이 아니고 이 저장소의 CI가 설치하지 않음. 수치 결과만 `tests/galerkin/reference_values/bempp-cl/`에 저장하며 코드는 복사하지 않음 |
| PyNite 3.3.0(PyPI 배포 `PyNiteFEA`) | MIT | `galerkin.frame3d`를 위한 레퍼런스 3D 골조 해석기(해제와 부재 하중이 있는 공간 골조 하나, 부재 안 하중과 지지 스프링이 있는 골조 셋). 생성기가 해시 고정 PyPI 휠 `tests/galerkin/reference_values/pynite/requirements.txt`로 별도 환경에 설치함. 의존성이 아니고 이 저장소의 CI가 설치하지 않음. 부재가 Euler–Bernoulli임을 확인하고 국소 축을 맞추려고 부재 강성 소스(MIT)를 읽었음. 수치 결과만 `tests/galerkin/reference_values/pynite/`에 저장하며 코드는 복사하지 않음 |
| NLopt 2.11.0(PyPI 배포 `nlopt`, nlopt-python 휠) | LGPL-2.1-or-later(컴파일된 라이브러리; Python 래퍼와 MMA/CCSA 코드는 MIT) | 3D 위상 최적화의 이동 점근선 갱신을 위한 레퍼런스 최적화기(Svanberg의 외팔보, 볼록 막대, 3D 외팔보). scikit-fem, NumPy, SciPy와 함께 생성기가 해시 고정 PyPI 휠 `tests/galerkin/reference_values/nlopt/requirements.txt`로 별도 환경에 설치함. 의존성이 아니고 이 저장소의 CI가 설치하지 않으며 소스는 읽지 않음. 수치 결과만 `tests/galerkin/reference_values/nlopt/`에 저장하며 코드는 복사하지 않음 |
| CalculiX CrunchiX 2.21(Ubuntu 패키지 `calculix-ccx` 2.21-1) | GPL-2.0-or-later | 회전하는 블록의 진동수(`galerkin.rotating_modes3d`)를 위한 레퍼런스 유한요소 프로그램. 생성기가 쓴 입력 파일로 별도 프로그램으로 실행함. 의존성이 아니고 이 저장소의 CI가 설치하지 않으며 소스를 읽지 않음. 수치 결과만 `tests/galerkin/reference_values/calculix/`에 저장하고 코드는 복사하지 않음 |
| Clawpack 5.15.0(PyPI 배포 `clawpack`, gfortran으로 빌드한 sdist) | BSD-3-Clause | 2D 압축성 유동 해석기를 위한 레퍼런스 유한체적 해석기: Lax와 Liu의 네 사분면 리만 문제 구성 3, 1200 × 1200 셀. NumPy, SciPy, Matplotlib와 함께 생성기가 해시 고정 sdist와 휠 `tests/galerkin/reference_values/clawpack/requirements.txt`로 별도 환경에 설치함. 의존성이 아니고 이 저장소의 CI가 설치하지 않으며 소스는 읽지 않음. 수치 결과만 `tests/galerkin/reference_values/clawpack/`에 저장하며 코드는 복사하지 않음 |
| DEVSIM 2.13.1(PyPI 배포 `devsim`, cp39-abi3 휠) | Apache-2.0(휠에는 NOTICE에 따라 LGPL-2.1인 AMD와 UMFPACK, MPL-2.0인 Eigen, 허용 라이선스 부분이 들어 있음) | 2D drift-diffusion 해석기를 위한 레퍼런스 소자 시뮬레이터: 같은 절점의 1D erf 경사 pn 다이오드(SRH). scipy-openblas32, NumPy, SciPy와 함께 생성기가 해시 고정 PyPI 휠 `tests/galerkin/reference_values/devsim/requirements.txt`로 별도 환경에 설치함. 의존성이 아니고 이 저장소의 CI가 설치하지 않으며 소스는 읽지 않음. 수치 결과만 `tests/galerkin/reference_values/devsim/`에 저장하며 코드는 복사하지 않음 |
| PyBaMM 26.12.1.0(PyPI 배포 `pybamm`, `pybammsolvers` 0.14.1과 CasADi 3.8.1 포함) | BSD-3-Clause(PyBaMM, pybammsolvers); CasADi는 LGPL-3.0-or-later(메타데이터 기준) | [리튬 이온 P2D 전지](packages/galerkin/lithium_ion.md#pybamm-레퍼런스v12) 레퍼런스 도구: 시험용으로 지어낸 전지의 DFN 모델을 경우마다 세 메시에서 풂. 필요한 의존성과 함께 별도 환경에 설치하고 원격 측정은 끔; 의존성이나 어떤 extra에도 넣지 않으며(CasADi는 LGPL) 이 저장소의 CI도 설치하지 않음. 생성기 `tests/galerkin/reference_values/pybamm/generate_lithium_ion_p2d.py`만 가져오며, 수치 결과만 `tests/galerkin/reference_values/pybamm/`에 저장하고 코드는 복사하지 않음 |
| VTK 9.5.2와 netCDF4 1.7.2(PyPI 배포 `vtk`, `netCDF4`, meshio 5.3.5와 함께; 휠에 SEACAS Exodus, netCDF-C, HDF5 동봉) | BSD-3-Clause(VTK); MIT(netCDF4) | Exodus II·VTU 판독기의 레퍼런스 도구. `tests/simcase/data/exodus/`와 `tests/simcase/data/vtu/`의 고정 파일을 쓰고, 그 파일과 simcase가 쓴 Exodus 파일을 별도 환경에서 한 번 읽음(비공개 연구 저장소의 연구 스크립트). 의존성이 아니고 이 저장소의 CI가 설치하지 않음. 판독값만 `tests/simcase/reference_values/vtk/`에 저장하며 코드는 복사하지 않음 |
| VTK 9.7.3과 PlasmaPy 2026.2.0(PyPI 배포 `vtk`, `plasmapy`) | BSD-3-Clause(둘 다) | [입자 추적](packages/galerkin/particle_tracing.md)의 레퍼런스 도구. 항력을 받는 구의 끝점(VTK의 Lagrangian 입자 추적기)과 균일장 속 양성자의 끝점(PlasmaPy의 Boris 단계). 별도 환경에 설치하며 의존이 아니고 이 저장소의 CI가 설치하지 않음. 수치만 `tests/galerkin/reference_values/vtk/`와 `tests/galerkin/reference_values/plasmapy/`에 저장하고 코드는 복사하지 않음 |
| Optiland 0.7.0(PyPI 배포 `optiland`) | MIT. 휠에는 refractiveindex.info 자료(CC0 1.0), Lucide 아이콘(ISC), GUI 글꼴(OFL-1.1)도 들어 있음 | [광선 추적](packages/galerkin/ray_tracing.md)의 레퍼런스 도구. 유리구를 지나는 광선 40개. 별도 환경에 설치하며 의존이 아니고 이 저장소의 CI가 설치하지 않음. 수치만 `tests/galerkin/reference_values/optiland/`에 저장하고 코드나 자료는 복사하지 않음 |
| GetDP 3.2.0과 ngspice 42(Ubuntu 24.04 패키지 `getdp`, `ngspice`) | GPL-2.0-or-later(GetDP); BSD-3-Clause, 일부 파일은 다른 라이선스(ngspice) | 2D 과도 와전류와 회로의 결합을 비교하는 레퍼런스 도구(`tests/galerkin/test_crosscheck_circuit_eddy_current.py`). 비공개 연구 저장소의 생성기가 이 비교를 위해 쓴 입력으로 각각 별도 프로그램으로 실행함. GetDP 소스는 읽지 않음. 의존성이 아니고 이 저장소의 CI가 설치하지 않음. 수치 결과만 저장함 |
| Node.js | MIT | CI에서 Studio JavaScript 검사 실행 |
| Chrome 또는 Chromium | Chrome 약관 / BSD-3-Clause | CI Studio 브라우저 검사에 이미 설치된 브라우저 사용 |
| Pyodide 314.0.8(npm 패키지 `pyodide`와 그 npm 의존성 `ws`, `@types/emscripten`, 그리고 Pyodide CDN의 NumPy 2.4.6·SciPy 1.18.0 빌드) | MPL-2.0(Pyodide), MIT(`ws`, `@types/emscripten`), BSD-3-Clause(NumPy와 SciPy, 그 wheel이 담은 구성 요소 포함) | CI에서 Node로 [브라우저 런타임 스모크 검사](development.md#ci가-돌리는-것)를 실행(`tools/pyodide_smoke/`). 실행 때 수정 없이 내려받고 `package-lock.json`과 SHA-256으로 고정하며, 저장소나 배포판에 복사하지 않고 패키지 코드가 import하지 않음 |
| Playwright 1.63.0(npm 패키지 `playwright`와 `playwright-core`, 그리고 그 버전이 내려받는 Chromium 빌드) | Apache-2.0(Playwright), BSD-3-Clause(Chromium, 그것이 담은 구성 요소 포함) | CI에서 [Studio 3D 면 브라우저 검사](development.md#ci가-돌리는-것)를 실행(`tools/studio_browser/`). 실행 때 수정 없이 내려받고 `package-lock.json`으로 고정하며, 저장소나 배포판에 복사하지 않고 패키지 코드가 import하지 않음 |
| GitHub Actions `actions/checkout`, `actions/setup-python`, `actions/setup-node`, `actions/upload-artifact`, `actions/cache` | MIT | CI 전용. 커밋으로 고정 |

## 데이터와 출판 수치

| 출처 | 조건 | 쓰는 방식 |
|---|---|---|
| [refractiveindex.info 데이터베이스](https://github.com/polyanskiy/refractiveindex.info-database) | CC0-1.0 | 일부 표와 분산 계수를 physmat(`physmat/_tables.py`, `physmat/library.py`)에 포함. CI는 `tools/rii-revision.txt`에 고정한 커밋을 내려받으며 그 사본은 배포하지 않음. 인용과 기록별 출처: [physmat NOTICE](../../../../packages/physmat/NOTICE) |
| [NIST MBE PMI 시험 모델](https://www.nist.gov/ctl/smart-connected-systems-division/smart-connected-manufacturing-systems-group/mbe-pmi-0), `NIST-PMI-STEP-Files.zip`(2024-06-19) | 내려받기 페이지: "The test cases, CAD models, and STEP files can be used without any restrictions"; NIST는 출처 표시를 부탁하고 홍보물에 로고 사용을 허락하지 않음 | [CAD 부품 수용 기준](packages/simcase/cad_part_acceptance.md#독립-값)을 위해 AP203 형상 전용 STEP 파일 셋(FTC-11, CTC-01, CTC-05)을 `tests/simcase/data/cad_step/nist/`에 고치지 않고 보관하고 그곳에 출처를 밝힘. 배포하지 않음 |
| G. R. Hadley, J. Lightwave Technol. 20(7), 1210 (2002) | 출판된 사실 | `galerkin-refsol`의 benchmark 값. femwell(GPL-3.0)과 함께 공개된 표와 대조했고 숫자만 옮겼으며 코드·글은 옮기지 않음. [galerkin-refsol NOTICE](../../../../packages/galerkin-refsol/NOTICE) 참고 |
| NAFEMS T4 벤치마크 목표값((0.6, 0.2) m에서 18.3 °C), DIANA FEA 튜토리얼(NAFEMS, *The Standard NAFEMS Benchmarks*, 1990 인용)과 FEATool `ex_heattransfer4.m`(Cameron, Casey, Simpson, *Benchmark Tests for Thermal Analysis*, NAFEMS, 1986 인용)에서 옮김 | 출판된 사실 | `refsol.thermal_convection`의 문제 설정과 목표값. 숫자만 옮겼으며 두 문서의 글·코드는 옮기지 않음. [galerkin-refsol NOTICE](../../../../packages/galerkin-refsol/NOTICE) 참고 |
| handbook 유형의 열·기계 상수 | 근사 예제 입력 | 인증된 측정값이 아님. [자산 출처](assets.md) 참고 |
| J. G. Hust, A. B. Lankford, *Thermal conductivity of aluminum, copper, iron, and tungsten for temperatures from 1 K to the melting point*, NBSIR 84-3007, National Bureau of Standards (1984), [doi:10.6028/NBS.IR.84-3007](https://doi.org/10.6028/NBS.IR.84-3007) | 미국 정부 저작물: 미국 안에서는 저작권 대상이 아님(17 U.S.C. 105). 미국 밖에서의 지위는 그 법률이 정하지 않으므로 여기에는 사실만 적고 판단하지 않음 | `physmat/thermal.py`가 Cu, Al, W의 출판된 식과 적합 매개변수를 계산함. 표나 글은 옮기지 않음. NIST Cryogenic Material Properties의 OFHC 구리 적합식과 Ho, Powell, Liley 1972 권장값(출판 수치, 시험에 인용)과 대조함. [physmat NOTICE](../../../../packages/physmat/NOTICE) 참고 |
| C. Y. Ho, R. W. Powell, P. E. Liley, *Thermal conductivity of the elements*, J. Phys. Chem. Ref. Data 1, 279 (1972), [doi:10.1063/1.3253100](https://doi.org/10.1063/1.3253100) | © 1972 미국 상무부 장관(미국을 대표); 출판된 수치(사실)를 출처와 함께 인용 | 구리(p. 332, 150–1357.6 K)와 알루미늄(p. 305, 150–933.52 K)의 고체 권장값이 physmat 온도 표(`physmat/temperature_tables.json`)의 점임. 규소(p. 394)는 같은 파일에 미입력으로 남김. 그 수치와 쪽만 옮기고 그림이나 글은 옮기지 않음. [physmat NOTICE](../../../../packages/physmat/NOTICE) 참고 |
| R. A. Matula, J. Phys. Chem. Ref. Data 8, 1147 (1979), [doi:10.1063/1.555614](https://doi.org/10.1063/1.555614); P. D. Desai, H. M. James, C. Y. Ho, J. Phys. Chem. Ref. Data 13, 1131 (1984), [doi:10.1063/1.555725](https://doi.org/10.1063/1.555725) | © 미국 상무부 장관(미국을 대표), 저작권은 AIP와 ACS에 양도; 출판된 수치(사실)를 출처와 함께 인용 | 구리(Matula Table 2, p. 1161, 150–1357.6 K)와 알루미늄(Desai Table 1 보정 열, p. 1133, 150–933.52 K)의 비저항이 physmat 전기전도도 표의 점임. 그 수치와 쪽만 옮기고 그림이나 글은 옮기지 않음. [physmat NOTICE](../../../../packages/physmat/NOTICE) 참고 |

**FMI 함수 선언.** [`galerkin.state_space_export.export_fmu`](packages/galerkin/state_space_export.md)가 쓰는 C 텍스트에는 FMI(Functional Mock-up Interface) 함수의 선언이 들어 있으며, FMI 3.0.2의
`fmi3FunctionTypes.h`나 FMI 2.0.5의 `fmi2FunctionTypes.h`(둘 다 BSD-2-Clause, MODELISAR consortium과 Modelica Association Project "FMI")에서 생성했습니다. FMI의 헤더와 스키마는 이 저장소에 없습니다. 그 파일의 고지는 내보낸 모든 C 파일과
`packages/galerkin/NOTICE`에 있습니다.

## 비교용 레퍼런스 도구

다른 유한요소 도구를 돌린 비교 결과는 해석해 수용 기준과 따로 기록합니다. 두 도구가
일치한다는 사실을 수렴 근거로 쓰지 않습니다. 시험 전용 `crosscheck` extra로는 정한 대로
허용형 도구만 설치하고 위 목록에 적습니다. 기록 형식과 현재 사례는
[레퍼런스 비교](reference-comparisons.md)에 있습니다. 약한 copyleft 도구([외부 프로그램](#외부-프로그램)의
NGSolve)와 GPL 도구는 이 저장소가 import하거나 설치하지 않습니다. 쓰더라도 따로 설치한 수정 없는
프로그램을 자기 환경과 프로세스에서 돌리며, 소스는 읽거나 복사하지 않고 수치 결과만 보고합니다.
AGPL 도구는 여기서 쓰지 않습니다.

## 자동 검사

```bash
python tools/check_licenses.py --report .validation/licenses.json
```

설치된 메타데이터와 배포판마다 RECORD 파일 목록을 `importlib.metadata`로 읽으므로 라이선스
검사 도구를 따로 설치하지 않습니다. 다음 경우에 실패합니다.

- 설치된 배포판에 검토된 목록 항목이 없을 때
- 설치된 메타데이터가 다른 SPDX 식을 선언하거나, 항목에 없는 copyleft 라이선스를
  언급할 때(항목에 이유를 적은 경우 제외). 더 좁은 선언을 항목의 검토된 `metadata_spdx`로
  기록한 경우는 항목의 식에 OR가 없고 선언한 라이선스를 모두 기록했을 때만 통과
- 자체 패키지의 runtime·optional 의존성이 허용형이 아닐 때(external process는 대신 아래 GPL
  규칙으로 검사)
- 약한 copyleft 시험·도구 의존성에 `test_only` 표시가 없을 때
- GPL 배포판이 external process 항목이 아니거나, 기본 runtime 의존성이거나, 자체 코드가
  import할 때
- AGPL 계열이나 다른 네트워크 copyleft 계열(SSPL, EUPL, OSL, CPAL, RPL)의 식별자가 버전, 옛
  식별자, `+` 형식, LicenseRef- 이름을 가리지 않고 목록 항목이나 `bundled_files` 기록에 있거나,
  설치된 메타데이터가 그런 라이선스를 가리킬 때(external process라도)
- 자체 패키지가 Apache-2.0을 선언하지 않거나, 자체 배포판에 네이티브 파일(`.so`, `.dylib`,
  `.dll`, `.pyd`)이 하나라도 있을 때
- 제3자 배포판이 자기 Python 확장 모듈이 아닌 공유 라이브러리(`.so`, `.dylib`, `.dll`)를
  설치했는데, 그 목록 항목의 `bundled_files` glob 어디에도 맞지 않거나 맞는 기록이 현재 OS용이
  아닐 때
- SPDX 식이 copyleft이거나 단순한 허용형이 아닌(LicenseRef- 식별자, FTL, Qhull 같은 독점·비표준
  조건) `bundled_files` 기록에 검토 문구가 없거나, 배포판에 검사할 RECORD 파일 목록이 없을 때
- external process가 아닌 배포판의 `bundled_files` 기록에, 정책에 적힌 런타임 예외가 없는 GPL
  조건만 남을 때(그런 라이브러리는 OpenPhysics 프로세스에 로드됨)
- `browser_served` 항목이 허용형(또는 MPL-2.0 단독)이 아니거나, 수정 없음으로 기록되지 않았거나,
  라이선스 파일이 없거나, 그 폴더에 기록된 크기와 SHA-256의 기록된 파일만 정확히 있지 않을 때
- 이 문서나 영어 원문이 목록의 항목을 모두 나열하지 않을 때

CI는 고정된 Linux 환경, 설치한 휠만 담은 새 환경(배포 검사와 설치 시험), 그리고
Linux·macOS·Windows 설치 플랫폼 검사에서 이 검사를 돌리므로, 묶인 공유 라이브러리를 세 OS에서
각각 대조합니다. 제3자 휠 안에 정적으로 링크된 코드(Windows OpenBLAS DLL 안의 GCC 런타임,
matplotlib의 FreeType 등)는 이렇게 보이지 않으므로 직접 검토해
[묶인 구성 요소](#묶인-구성-요소)에 기록합니다.

의존성을 추가할 때: upstream 저장소의 LICENSE 파일로 라이선스를 확인하고, SPDX 식과 출처
URL을 목록에 항목으로 추가하고, CI 플랫폼마다 그 휠에 묶인 것을 확인해 적고, 이 문서와 영어
원문에 행을 추가하며, 번들하거나 복사하면 패키지 NOTICE에도 적습니다.

## 저장값 도구 목록

`tools/third_party_licenses.json`의 `external_tools`는 설치 의존성과 별개인 출처 목록입니다.
NGSolve 항목은 stored 방식이며 아직 값 기록은 없습니다. basix(`fenics-basix`) 항목은 stored 방식이며 비공개 연구 저장소의 생성기가 쓴 값 기록 `maxwell3d_p2_lossy_m4` 하나가 있습니다. modesolver 항목은 stored 방식이며 값 기록 `soi_strip_modes` 하나가 있습니다. magpylib 항목은 stored 방식이며 값 기록이 둘입니다. 비공개 연구 저장소의 생성기가 쓴 `magpylib_cuboid_fields`와, 추적되는 생성기가 별도 환경에서 쓴 `magpylib_cylinder_fields`입니다. EMpy 항목은 stored 방식이며, 추적되는 생성기가 별도 환경에서 쓴 값 기록 `strip_square_modes` 하나가 있습니다. cadquery-ocp(OCCT) 항목은 stored 방식이며, 별도 환경과 프로세스에서 그것을 돌리는 연구 스크립트가 쓴 값 기록 `cad_part_nist_step` 하나가 있습니다. pyMOR 항목은 stored 방식이며 비공개 연구 저장소의 생성기가 쓴 값 기록 `thermal_block_reduced_basis` 하나가 있습니다. miepython 항목은 stored 방식이며, 추적되는 생성기가 별도 환경에서 쓴 값 기록 `miepython_pec_sphere_ka1` 하나가 있습니다. VTK 항목은 stored 방식이며 값 기록 `exodus_simcase_files_m1_m3`, `exodus_foreign_files`, `vtu_written_by_vtk` 세 개를 비공개 연구 저장소의 연구 스크립트가 썼고, `particle_drag` 하나를 추적되는 생성기가 별도 환경에서 썼습니다. netCDF4 항목은 그중 `exodus_foreign_files` 하나가 있습니다. Clawpack 항목은 stored 방식이며, 추적되는 생성기가 별도 환경에서 쓴 값 기록 `lax_liu3` 하나가 있습니다. PlasmaPy 항목은 stored 방식이며, 추적되는 생성기가 별도 환경에서 쓴 값 기록 `particle_boris` 하나가 있습니다. Optiland 항목도 stored 방식이며, 같은 방법으로 쓴 값 기록 `ball_lens` 하나가 있습니다. 로더와 감사 형식은
[저장 레퍼런스 값](stored-reference-values.md)을 따릅니다. 기존 의존성 허용 규칙은 그대로입니다.

## 레퍼런스 import 경계

| 도구 | Mode | 범위 |
|---|---|---|
| `scikit-rf` | live | 주파수별 네트워크 및 Touchstone; 필수 CI, [범위/측정](packages/sipi/network_validation.md) |
| `scikit-fem` | live | 기존 허용형 비교 시험; 필수 CI |
| `symfem` | live | 기존 허용형 요소 비교; 필수 CI |
| `ngsolve` | stored | 별도 생성 환경; 아직 값 기록은 커밋되지 않음 |
| `modesolver` | stored | 별도 생성 환경; 값 기록 하나(`tests/simcase/reference_values/modesolver/soi_strip_modes.json`) |
| `empy` | stored | 별도 생성 환경; 값 기록 하나(`tests/simcase/reference_values/empy/strip_square_modes.json`); 옆의 추적되는 생성기만 import함 |
| `cadquery-ocp` | stored | 별도 생성 환경과 프로세스; `studies/cad_part_reference_values.py`가 쓴 값 기록 하나(`tests/simcase/reference_values/occt/cad_part_nist_step.json`); 이 트리에서 import하는 곳 없음 |
| `fenics-basix` | stored | 별도 생성 환경; 값 기록 하나(`tests/galerkin/reference_values/fenics-basix/maxwell3d_p2_lossy_m4.json`) |
| `magpylib` | stored | 별도 생성 환경; 값 기록 둘(`tests/refsol/reference_values/magpylib/cuboid_fields.json`, `tests/refsol/reference_values/magpylib/cylinder_fields.json`); 옆의 추적되는 원기둥 생성기만 import함 |
| `pymor` | stored | 별도 생성 환경; 값 기록 하나(`tests/galerkin/reference_values/pymor/thermal_block_reduced_basis.json`); 추적되는 import 없음 |
| `miepython` | stored | 별도 생성 환경; 값 기록 하나(`tests/galerkin/reference_values/miepython/pec_sphere_ka1.json`); 옆의 추적되는 생성기만 import함 |
| `bempp-cl` | stored | 별도 생성 환경; 값 기록 둘(`tests/galerkin/reference_values/bempp-cl/`의 `rigid_scattering.json`, `vibrating_solid.json`); 옆의 추적되는 생성기만 import함 |
| `pynite` | stored | 별도 생성 환경; 값 기록 둘(`tests/galerkin/reference_values/pynite/pynite_frame3d_references.json`, `pynite_frame3d_loads_references.json`); 옆의 추적되는 생성기들만 import함 |
| `nlopt` | stored | 별도 생성 환경; 값 기록 하나(`tests/galerkin/reference_values/nlopt/nlopt_mma_references.json`); 옆의 추적되는 생성기만 import함 |
| `calculix-ccx` | stored | 별도 생성 환경과 프로세스; 값 기록 둘(`tests/galerkin/reference_values/calculix/calculix_rotating_block.json`, `calculix_rotating_block_nlgeom.json`); 옆의 추적되는 생성기가 프로그램을 실행하며 이 저장소의 어떤 코드도 import하지 않음 |
| `clawpack` | stored | 별도 생성 환경; 값 기록 하나(`tests/galerkin/reference_values/clawpack/lax_liu3.json`, NPZ payload 포함); 옆의 추적되는 생성기만 import함 |
| `devsim` | stored | 별도 생성 환경, scipy-openblas32와 함께; 값 기록 하나(`tests/galerkin/reference_values/devsim/devsim_erf_diode_1d.json`); 옆의 추적되는 생성기만 import함 |
| `pybamm` | stored | 별도 생성 환경(CasADi, LGPL을 설치함); 값 기록 하나(`tests/galerkin/reference_values/pybamm/lithium_ion_p2d.json`); 옆의 추적되는 생성기만 가져옴 |
| `vtk` | stored | 별도 생성 환경; 값 기록 네 개(`tests/simcase/reference_values/vtk/exodus_simcase_files.json`, `exodus_foreign_files.json`, `vtu_written_by_vtk.json`, `tests/galerkin/reference_values/vtk/particle_drag.json`); 마지막 기록 옆의 추적되는 생성기만 import함 |
| `plasmapy` | stored | 별도 생성 환경; 값 기록 하나(`tests/galerkin/reference_values/plasmapy/particle_boris.json`); 옆의 추적되는 생성기만 import함 |
| `optiland` | stored | 별도 생성 환경; 값 기록 하나(`tests/galerkin/reference_values/optiland/ball_lens.json`); 옆의 추적되는 생성기만 import함 |
| `netCDF4` | stored | vtk·meshio와 같은 별도 생성 환경; 값 기록 하나(`tests/simcase/reference_values/vtk/exodus_foreign_files.json`); 추적되는 importer 없음 |
| `getdp` | stored | 이 저장소 밖에서 실행한 별도 프로그램(GPL); 값 기록 둘(`tests/galerkin/reference_values/getdp/`의 `circuit_half_solenoid.json`과 `circuit_wire_3d.json`); 추적되는 importer 없음 |
| `ngspice` | stored | 이 저장소 밖에서 실행한 별도 프로그램; 값 기록 하나(`tests/galerkin/reference_values/ngspice/circuit_transformer.json`); 추적되는 importer 없음 |

정적 구역 검사는 git 추적 Python 소스를 읽으며 실행하거나 import하지 않습니다.
비허용형 레퍼런스는 목록에 등록된 시험 함수 안에서 늦게, 또는 등록된 생성기·연구에서만
불러올 수 있습니다. 배포 코드·예제·conftest·공용 도우미에서는 불러올 수 없습니다.
Gmsh는 별도 프로세스 백엔드이며 이 트리 어디에서도 import할 수 없습니다.
목록 정책의 `external_process_allowlist` 예외는 `gmsh`뿐이며 항목 추가로 예외를 얻을 수 없습니다.
이 경계는 새 설치 도구를 허용하지 않습니다. 실제 자격을 갖춘 도구 도입 전까지
설치 라이선스 검사기는 같은 프로세스의 GPL·AGPL을 계속 거부합니다.

저장소 루트에서 `python tools/check_reference_zones.py` 또는
`python -m pytest -q tools/tests/test_reference_zones.py`를 실행합니다.
한계·예제는 [개발 안내](development.md#reference-import-checks)를 참조하세요.
