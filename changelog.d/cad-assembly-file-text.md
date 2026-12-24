# Fixed

## English

- simcase: **an assembly whose part definition imports a STEP file of more than 128 KiB is read**: Studio's reader, the CAD worker's reader and the server leave every part definition's file text out of the 128 KiB document limit, hold the 10 MiB of file text for the whole assembly, and give the request 3 s more per MiB of it. The 10 MiB sum refuses no assembly that opened before, since the old count refused any assembly with more than 128 KiB of text first.

## 한국어

- simcase: **부품 정의가 128 KiB보다 큰 STEP 파일을 가져오는 조립체를 읽습니다**: Studio의 읽기, CAD 작업기의 읽기, 서버가 모든 부품 정의의 파일 텍스트를 128 KiB 문서 한도에서 빼고, 10 MiB 파일 텍스트 한도를 조립체 전체에 지키며, 그 MiB마다 요청에 3 s를 더 줍니다. 10 MiB 합은 전에 열리던 조립체를 하나도 거부하지 않습니다. 옛 셈이 텍스트가 128 KiB를 넘는 조립체를 먼저 모두 거부했기 때문입니다.
