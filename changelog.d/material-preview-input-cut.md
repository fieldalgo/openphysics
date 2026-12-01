# Fixed

## English

- `simcase`: **Studio's material preview no longer repeats a long refused input whole.** A field written as a 320,000-character string came back in the 422's `input`, a 320 KB reply. A string input longer than 80 characters is now cut, with its length: `1111…1 (320,000 characters)`. A shorter input is shown as before. [Studio routes](docs/packages/simcase/overview.md).

## 한국어

- `simcase`: **Studio의 재료 미리보기가 거부한 긴 입력을 더는 통째로 되풀이하지 않습니다.** 320,000자 글로 쓴 칸이 422의 `input`에 그대로 돌아와 320 KB 응답이 되었습니다. 이제 80자보다 긴 글 입력은 잘라서 길이를 붙입니다: `1111…1 (320,000 characters)`. 더 짧은 입력은 예전처럼 보입니다. [Studio 경로](packages/simcase/overview.md).
