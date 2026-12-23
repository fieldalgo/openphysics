# Fixed

## English

- Studio CAD worker: **kept defeature results count in the import cache's limit of 1 GiB and are removed in their turn.** The step that keeps the cache within its limit looked only at files whose name begins with the 64 digits of a key, and a kept defeature's begins with `defeature-`: such results were neither counted nor ever removed, so the cache could grow without a limit. Results kept by earlier workers are counted and removed too. No reply changes: a removed result is made again.

## 한국어

- Studio CAD 작업기: **간직한 defeature 결과를 가져오기 캐시의 한도 1 GiB에 넣어 세고, 오래된 차례대로 지웁니다.** 캐시를 한도 안에 두는 단계는 이름이 키의 64자리로 시작하는 파일만 보았는데, 간직한 defeature의 이름은 `defeature-`로 시작합니다. 그래서 이 결과들은 세지도 지우지도 않았고, 캐시가 한도 없이 커질 수 있었습니다. 이전 작업기가 간직한 결과도 세고 지웁니다. 응답은 바뀌지 않습니다. 지워진 결과는 다시 만듭니다.
