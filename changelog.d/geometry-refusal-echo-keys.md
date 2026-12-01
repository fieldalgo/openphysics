# Changed

## English

- `simcase`: **the version 1 geometry reader's wrong-value and unknown-key refusals also show at most 40 characters of the request.** *expected a number, got …* repeated a wrong value whole (a list of 100,000 ones gave a 300 KB reply), and *unknown key …* repeated a key whole. Both now show the value or key as the other refusals do: text in double quotes, cut after 40 characters with its length. An unknown key reads *unknown key "circle_segments"* (was `'circle_segments'`).

## 한국어

- `simcase`: **버전 1 형상 읽기의 잘못된 값 거부와 모르는 키 거부도 요청을 최대 40자까지만 보여 줍니다.** *expected a number, got …*는 잘못된 값을 통째로 되풀이했고(1 100,000개의 목록은 300 KB 응답), *unknown key …*는 키를 통째로 되풀이했습니다. 이제 둘 다 다른 거부처럼 값이나 키를 보여 줍니다: 글은 큰따옴표로, 40자에서 자르고 길이를 붙입니다. 모르는 키는 *unknown key "circle_segments"*로 읽힙니다(전에는 `'circle_segments'`).
