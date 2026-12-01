# Fixed

## English

- `simcase`: **Studio's material preview no longer repeats a long refused input or material name whole.** A 320,000-character string came back whole: in the 422's `input` for a number field, a missing name, a list body or a name given as an object, and in the 404 for an unknown name. Each reply was about 320 KB. An input whose text (a string, or the JSON of any other value) is longer than 80 characters is now cut, with its length: `9999…9 (320,000 characters)`. The 404 shows a name longer than 80 characters cut the same way, in its quotes, with its other words as before. Shorter inputs and names are shown as before. [Studio routes](docs/packages/simcase/overview.md).

## 한국어

- `simcase`: **Studio의 재료 미리보기가 거부한 긴 입력이나 재료 이름을 더는 통째로 되풀이하지 않습니다.** 320,000자 글이 그대로 돌아왔습니다. 숫자 칸, 빠진 이름, 목록 본문, 객체로 준 이름에서는 422의 `input`으로, 모르는 이름에서는 404로 돌아와 응답마다 약 320 KB가 되었습니다. 이제 글(문자열, 또는 다른 값의 JSON)이 80자보다 긴 입력은 잘라서 길이를 붙입니다: `9999…9 (320,000 characters)`. 404는 80자보다 긴 이름을 따옴표 안에서 같은 방식으로 자르고, 나머지 말은 그대로입니다. 더 짧은 입력과 이름은 예전처럼 보입니다. [Studio 경로](packages/simcase/overview.md).
