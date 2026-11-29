# Fixed

## English

- `simcase` Studio: **the 3D cut export takes a plain decimal number for `at`.** `export/cut.csv?at=` accepted anything Python's `Fraction` reads ("1/3", " 2", "2\n", "1_0") and wrote the text into its `# cut plane:` header line, so a trailing newline split the header. It now takes only a decimal number, as JavaScript's `String(Number)` writes one ("0.5", "-3", "1e-7"). Anything else answers 400 in the route's existing words. Check Z4: "1/3", "2\n", " 2", "1_0", "nan" and "inf" answer 400; "2", "2.5", "1e0" and "-0" answer 200 with the header line unchanged. [3D view, run](docs/packages/simcase/studio_3d.md#run).

## 한국어

- `simcase` Studio: **3D 단면 내보내기의 `at`은 보통의 십진수만 받습니다.** `export/cut.csv?at=`가 Python `Fraction`이 읽는 것은 무엇이든("1/3", " 2", "2\n", "1_0") 받아 그 글자를 `# cut plane:` 머리 줄에 썼으므로, 끝의 줄바꿈이 머리 줄을 갈랐습니다. 이제 JavaScript의 `String(Number)`가 쓰는 십진수("0.5", "-3", "1e-7")만 받고, 다른 것은 경로의 기존 문구로 400에 답합니다. 확인 Z4: "1/3", "2\n", " 2", "1_0", "nan", "inf"는 400, "2", "2.5", "1e0", "-0"은 머리 줄이 그대로인 200. [3D 보기, 실행](packages/simcase/studio_3d.md#실행).
