# Fixed

## English

- `galerkin`, `meshine`: **`write_msh` writes LF line ends on every OS.** Both writers opened the file in text mode without fixing the newline, so on Windows every line ended in CRLF and the file's bytes depended on the OS that wrote it; a tool that splits the file at LF then saw `"$Elements\r"` instead of `"$Elements"` (8 `test_galerkin_msh_resave.py` and `test_galerkin_msh_winding.py` failures and 3 `test_galerkin_msh_names.py` failures in a Windows Server 2022 run). They now write `\n` only, so Linux and macOS output is byte for byte unchanged and Windows output equals it. `galerkin.read_msh` already read a CRLF file the same as an LF one, and still does. [galerkin overview](docs/packages/galerkin/overview.md), [meshine overview](docs/packages/meshine/overview.md).

## 한국어

- `galerkin`, `meshine`: **`write_msh`가 어느 OS에서나 LF 줄 끝으로 씁니다.** 두 작성기가 줄바꿈을 정하지 않은 텍스트 모드로 파일을 열어 Windows에서는 모든 줄이 CRLF로 끝났고, 파일의 바이트가 쓴 OS에 따라 달랐습니다. 그래서 파일을 LF에서 나누는 도구는 `"$Elements"` 대신 `"$Elements\r"`를 보았습니다(Windows Server 2022 실행에서 `test_galerkin_msh_resave.py`·`test_galerkin_msh_winding.py` 실패 8개, `test_galerkin_msh_names.py` 실패 3개). 이제 `\n`만 쓰므로 Linux와 macOS 출력은 바이트 단위로 그대로이고 Windows 출력도 같아집니다. `galerkin.read_msh`는 원래 CRLF 파일을 LF 파일과 똑같이 읽었고 지금도 그렇습니다. [galerkin 개요](packages/galerkin/overview.md), [meshine 개요](packages/meshine/overview.md).
