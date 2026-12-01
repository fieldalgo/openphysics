# Changed

## English

- `simcase`: **a version 1 geometry refusal repeats at most 40 characters of the request, in double quotes, never a Python repr.** The far-outside, grid-range and expression refusals repeated the whole text, so a 320,000-character literal gave a 320 KB reply. They now show the text in double quotes, cut after 40 characters with its length (`"2 * 1111…" (69 characters)`), and a number by its text. A parameter's bare number, a ratio, is *far outside the range of a double; no value can be stored.*, no longer *far outside the pm grid*. [Geometry documents](docs/packages/simcase/geometry_document.md).

## 한국어

- `simcase`: **버전 1 형상의 거부 문구가 요청을 최대 40자까지 큰따옴표로 보여 주며, Python repr은 쓰지 않습니다.** 범위 밖, 격자 범위, 식 거부가 글 전체를 되풀이해서 320,000자 리터럴이 320 KB 응답이 되었습니다. 이제 글을 큰따옴표로 보이되 40자에서 자르고 길이를 붙이며(`"2 * 1111…" (69 characters)`), 숫자는 그 글로 보입니다. 매개변수의 맨 숫자(비율)는 *far outside the pm grid*가 아니라 *far outside the range of a double; no value can be stored.*입니다. [형상 문서](packages/simcase/geometry_document.md).
