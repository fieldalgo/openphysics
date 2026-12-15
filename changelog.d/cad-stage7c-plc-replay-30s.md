# Changed

## English

- `simcase`: **The CAD stage 7c contract lets Studio wait 30 s for the worker's replay for meshing.** Only that request changes: it waits 30 s plus 3 s per MiB of file text, where every other request keeps 20 s plus 3 s per MiB. The bound on curved-face applications stays at 400. The case at that bound took 21.7 s once and timed out at 20 s once on CI, and took 21.8 s on macOS.

## 한국어

- `simcase`: **CAD 7c단계 계약이 Studio가 작업기의 메시용 재생을 30 s까지 기다리게 합니다.** 바뀌는 것은 그 요청뿐입니다. 그 요청은 파일 글 MiB당 3 s를 더한 30 s를 기다리고, 다른 모든 요청은 MiB당 3 s를 더한 20 s를 유지합니다. 곡면 적용의 한계는 400 그대로입니다. 그 한계의 사례는 CI에서 한 번 21.7 s가 걸렸고 한 번 20 s에서 시간 초과로 끝났으며, macOS에서 21.8 s가 걸렸습니다.
