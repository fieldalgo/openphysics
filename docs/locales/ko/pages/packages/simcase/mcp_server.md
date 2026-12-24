# AI 에이전트용 MCP 서버

[English](../../../../../packages/simcase/mcp_server.md) | **한국어**

[simcase 개요](overview.md)

`simcase-mcp`는 simcase 명령줄을 [Model Context Protocol](https://modelcontextprotocol.io)(MCP)
도구로 stdio를 통해 AI 에이전트에 제공합니다. 에이전트는 한 폴더(작업 공간 루트) 안에서
시뮬레이션 문서를 검사·설명·수정·실행하고, 명령줄이 출력했을 내용을 그대로 읽습니다.

## 설치

서버는 공식 Python MCP SDK가 필요하며, 기본 설치에는 들어오지 않는 선택 extra입니다.

```sh
python -m pip install "simcase[mcp]"
```

이 extra는 `mcp>=2.3,<3`(MIT)을 요구합니다. SDK는 이 stdio 서버가 쓰지 않는 HTTP 묶음도
함께 설치합니다. 설치되는 배포판과 라이선스는 [서드파티 구성 요소](../../third-party.md#선택-extra)에
있습니다. extra가 없어도 `simcase`는 그대로 동작하고, `simcase-mcp`는 코드 2로 끝나며 다음을 출력합니다.

```text
error: the simcase MCP server needs the optional MCP SDK; install it with
    pip install "simcase[mcp]"
```

## 시작

```sh
simcase-mcp --root path/to/models
```

| 옵션 | 기본값 | 뜻 |
|---|---|---|
| `--root DIR` | 현재 폴더 | 작업 공간 루트. 도구는 이 안에서만 읽고 씁니다 |
| `--timeout S` | 120 | 호출 한 번의 벽시계 시간(초, `simcase_run` 외 모든 도구) |
| `--run-timeout S` | 1800 | `simcase_run` 호출 한 번의 벽시계 시간(초) |
| `--max-model-bytes N` | 16777216(16 MiB) | 도구가 읽는 모델 파일의 최대 크기 |
| `--max-output-bytes N` | 8388608(8 MiB) | 호출 한 번의 stdout, 그리고 stderr의 최대 크기 |

`python -m simcase.mcp_server`도 같은 명령입니다. 클라이언트가 서버를 시작하고 서버의
stdin·stdout으로 통신합니다. 네트워크 수신 대기는 없습니다.

### 클라이언트 설정

대부분의 MCP 클라이언트는 JSON `mcpServers` 항목을 받습니다. 클라이언트가 다른 폴더에서
서버를 시작할 수 있으므로 절대 경로를 씁니다.

```json
{
  "mcpServers": {
    "simcase": {
      "command": "/path/to/venv/bin/simcase-mcp",
      "args": ["--root", "/path/to/models"]
    }
  }
}
```

Windows에서는 명령이 `C:\\path\\to\\venv\\Scripts\\simcase-mcp.exe`입니다. Claude Code처럼
명령줄로 서버를 추가하는 클라이언트는
`claude mcp add simcase -- /path/to/venv/bin/simcase-mcp --root /path/to/models`로 추가합니다.

## 도구

[명령줄](overview.md)의 하위 명령마다 도구 하나이며, 옵션도 같고 그 이상은 없습니다.

| 도구 | 인수 | 명령줄 | 쓰는 것 |
|---|---|---|---|
| `simcase_validate` | `model`, `json`, `strict` | `simcase validate [--json] [--strict] MODEL` | 없음 |
| `simcase_explain` | `model`, `json` | `simcase explain [--json] MODEL` | 없음 |
| `simcase_fix` | `model`, `in_place` | `simcase fix [--in-place] MODEL` | `in_place`일 때만 모델 파일 |
| `simcase_run` | `model`, `out`, `strict`, `quiet` | `simcase run [--quiet] [--strict] [--out=OUT] MODEL` | 출력 폴더 |
| `simcase_example` | `name`(예제 이름 중 하나) | `simcase example NAME` | 없음. 파일을 읽지 않음 |
| `simcase_geometry` | `model`, `component` | `simcase geometry [--component=C] MODEL` | 없음 |
| `simcase_derive` | `result`, `requests`, `json` | `simcase derive [--json] RESULT REQUESTS` | 단면 VTU 파일(`RESULT` 기준 `output` 위치) |
| `simcase_material` | `result`, `for`, `keys`, `temperature`, `wavelength`, `frequency`, `direction`, `into`, `name`, `out` | `simcase material [--for=TYPE --keys=A,B --temperature=T --wavelength=W --frequency=F --direction=D] [--into=MODEL --name=NAME --out=OUT] RESULT` | `into`가 있을 때만 새 문서 `out` |
| `simcase_optimize` | `spec`, `out`, `json` | `simcase optimize [--json] [--out=OUT] SPEC` | `out`이 있을 때만 출력 폴더 |

`model`, `out`, `spec`([설계 최적화](optimization.md) spec), `result`(저장된 결과 폴더), `into`([`simcase material`](homogenization.md#결과를-재료로-쓰기)이 베끼는 문서), `requests`([파생값
요청](overview.md#파생값-프로브-적분-플럭스-단면)의 JSON 목록)는 작업 공간 루트 기준 상대 경로이고, `json`,
`strict`, `in_place`, `quiet`는 불리언(기본 false)입니다. `simcase_material`의 `result`에는 [라이브러리 재료](../../modeling/materials.md#라이브러리-재료를-문서에-넣기) `physmat:<이름>`을(여럿이면 빈칸으로 띄워) 줄 수도 있으며, `for`, `keys`, `temperature`, `wavelength`, `frequency`, `direction`은 이때 씁니다. 이 경우 파일을 읽지 않습니다. 이 여섯과 `out`, `into`, `name`, `component`는 null일 수 있습니다. 모르는 인수는
거부합니다. 서버는 `simcase derive`를 시작하기 전에 요청 파일을 읽고, 절대 경로이거나 작업 공간 루트 밖으로
풀리는 단면 `output`을 거부합니다.

호출마다 작업 공간 루트를 작업 폴더로 하여 `python -X utf8 -P -m simcase ARGV`를 자식
프로세스로 실행합니다. 결과는 그 명령이 출력한 내용 그대로입니다.

* 텍스트 내용은 stdout이고, stderr가 비어 있지 않으면 두 번째 텍스트로 stderr가 붙습니다.
* 구조화 내용은 `{"exit_code", "stdout", "stderr", "argv", "refusal"}`이며, `argv`는 호출이 실행한
  명령줄입니다.
* `isError`는 종료 코드가 0이 아니거나(0 유효 또는 실행 성공, 1 실행 실패, 2 문서 오류,
  3 `strict` 때문에만 거부) 서버가 호출을 거부했을 때 참입니다.

따라서 작업 공간 루트에서 실행한 `simcase validate --json thermal_slab.json`은 도구 호출
`simcase_validate {"model": "thermal_slab.json", "json": true}`가 돌려주는 것과 같은 바이트를
출력합니다. 시험은 배포된 예제로 모든 도구에서 이를 바이트 단위로 확인합니다.

## 보안 모델

이 서버는 에이전트가 읽고 바꿔도 되는 한 폴더의 문서를 위한 것이며, 믿을 수 없는 사람의
문서를 위한 샌드박스가 아닙니다.

* **작업 공간 루트 하나.** 시작할 때 한 번 해석합니다(심볼릭 링크를 따라감). 모든 `model`과
  `out` 인수는 심볼릭 링크를 따라가고 `..`를 접은 결과가 루트 안에 있는 상대 경로여야 합니다.
  절대 경로(`/x`, `C:\x`, `C:x`, `\\server\share`), NUL 바이트, 루트를 벗어나는 경로는 프로세스를
  시작하기 전에 루트를 밝힌 메시지로 거부합니다. `simcase_run`의 기본 출력 폴더(모델 옆의
  `<model>_results`)와 `simcase_derive`의 `result` 폴더, `requests` 파일, 단면 `output`, `simcase_material`의
  `result` 폴더와 그 안의 두 파일, `into`, `out`, 그리고
  `simcase_optimize` spec이 가리키는 모델 파일(spec 기준 상대 경로이며, 절대 경로는 거부)도 같은 방식으로
  검사합니다. simcase 문서는 다른 파일을 가리키지 않으므로 이 검사가 호출이 읽고 쓰는 것을 모두 덮습니다.
* **옵션 주입 없음.** `-`로 시작하는 `model`, `spec`, `result`, `requests`는 `./<경로>`로, `out`과 `component`는
  `--out=<값>`, `--component=<값>`으로 넘기며(`into`와 `name`도 같음), 예제 이름은 예제 중 하나여야 합니다. 작업 공간의
  `simcase` 폴더는 설치된 패키지를 가리지 못합니다(`-P`).
* **한도.** 모델 파일 크기, 호출마다의 벽시계 시간(시간이 다하면 자식, POSIX에서는 그 세션의
  모든 프로세스를 죽이고 한도를 밝힌 오류를 돌려줌), stdout과 stderr 크기(한도를 넘으면 자식을
  죽이고 호출을 거부하며, 출력을 몰래 자르지 않음). 한 번에 호출 하나만 실행합니다.
* **stdio만.** HTTP, SSE 등 다른 전송이 없고, 수신 대기가 없으며, 서버는 네트워크 연결을 열지
  않습니다. 자식은 서버의 환경 변수를 물려받습니다.

덮지 않는 것:

* **메모리**는 제한하지 않습니다. 실행은 명령줄만큼 메모리를 씁니다.
* **경쟁 상태.** 검사와 자식의 열기 사이에 다른 프로세스가 검사한 경로를 심볼릭 링크로 바꾸는
  것(TOCTOU)은 막지 않습니다. 믿을 수 없는 쓰기 주체와 작업 공간 루트를 공유하지 마십시오.
* **메시 한도.** `simcase.mesh_limits`의 메시 한도는 적용하지 않습니다. 명령줄이 적용하지 않고,
  도구는 명령줄이 출력하는 것을 출력하기 때문입니다.

## 제한

* 도구만 있습니다. MCP 리소스, 프롬프트, 샘플링, 진행 알림, 인증은 없습니다. 문서는 인라인
  텍스트가 아니라 경로로 넘깁니다.
* Linux x86_64, CPython 3.12, `mcp` 2.3.0에서 시험했습니다. macOS와 Windows는 시험하지
  않았습니다. Windows에서는 시간 한도가 자식 프로세스만 죽이고, 그것이 시작한 프로세스는 죽이지 않습니다.
