# Fixed

## English

- `simcase` Studio: **the 3D cut, probe and cut export read a bounded number.** `export/cut.csv?at=1e400`, POST `cut` with `"at": 1e400` and POST `probe` with `[1e400, 0, 0]` answered 500 (an overflow converting the length to metres), `at=1e999999999` kept a server thread building a number of a billion digits, and `at=５０５` (non-ASCII digits) was read as 505. The section (POST `/api/model3d/section`, where `at` = 1e9999999 took about 6 s to answer) reads the same rule. The four routes now read one number rule from the text before anything is computed: ASCII digits, at most 64 characters, a power of ten from −300 to 300. A number outside it answers 400 "at: the number is out of range (at most 64 characters, with a power of ten from -300 to 300)" (or "point: …"); non-ASCII digits keep the route's not-a-number words. Check Z4b. [3D view, run](docs/packages/simcase/studio_3d.md#run).

## 한국어

- `simcase` Studio: **3D 단면, 탐침, 단면 내보내기는 범위가 정해진 수를 읽습니다.** `export/cut.csv?at=1e400`, `"at": 1e400`인 POST `cut`, `[1e400, 0, 0]`인 POST `probe`는 500(길이를 미터로 바꾸다 넘침)으로 답했고, `at=1e999999999`는 서버 스레드가 십억 자리 수를 만들게 했으며, `at=５０５`(ASCII가 아닌 숫자)는 505로 읽혔습니다. 단면(POST `/api/model3d/section`, `at` = 1e9999999에 답하는 데 약 6초)도 같은 규칙을 읽습니다. 이제 네 경로는 무엇을 계산하기 전에 글자에서 한 규칙으로 수를 읽습니다: ASCII 숫자, 64자 이하, 10의 거듭제곱 −300에서 300. 그 밖의 수는 400 "at: the number is out of range (at most 64 characters, with a power of ten from -300 to 300)"(또는 "point: …")로 답하고, ASCII가 아닌 숫자는 경로의 기존 문구를 그대로 씁니다. 확인 Z4b. [3D 보기, 실행](packages/simcase/studio_3d.md#실행).
