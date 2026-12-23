# Changed

## English

- Studio CAD: **a second run on the same geometry no longer replays the model for its mesh.** The worker keeps the meshing input it made (the reply of a `--plc` replay) in the import cache and gives it again when only materials, loads, temperatures, studies, names or colours changed. The whole document is still read and checked, and its own temperatures are written into the kept reply. Anything geometric, another element size or tolerance, or another build of the worker makes a new one. Replies, mesh keys and records are byte for byte those of a server without a cache. As with every entry of the cache, only a request that ends within the limit of a plain replay (20 s + 3 s per MiB) leaves one.

## 한국어

- Studio CAD: **형상이 같으면 두 번째 실행부터 메시를 위해 모델을 다시 재생하지 않습니다.** 작업기는 만든 메시 입력(`--plc` 재생의 응답)을 가져오기 캐시에 간직하고, 재료, 하중, 온도, 해석, 이름, 색만 바뀌었을 때 그것을 다시 줍니다. 문서는 여전히 전체를 읽고 검사하며, 간직한 응답에는 그 문서의 온도를 써 넣습니다. 형상이 조금이라도 바뀌거나 요소 크기나 허용오차, 작업기의 빌드가 다르면 새로 만듭니다. 응답, 메시 키, 기록은 캐시가 없는 서버와 바이트까지 같습니다. 캐시의 다른 항목처럼, 보통 재생의 한도(20초 + MiB당 3초) 안에 끝난 요청만 항목을 남깁니다.
