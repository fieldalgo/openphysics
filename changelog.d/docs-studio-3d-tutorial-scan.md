# Changed

## English

- `simcase`: **the Studio 3D tutorial's check fails on an unclosed HTML comment and on a section that holds another number of quotes than it expects.** A stray `<!--` hid every later line from the quote scan, so the check asserted nothing after it and still reported no failure. The scan now names the line an unclosed comment opened on, and each section's quote count (13, 19, 11, 10, 6, 19 and 7) is asserted. A page that fails these checks is reported before the browser steps start. [Tutorial](docs/packages/simcase/studio_3d_tutorial.md).

## 한국어

- `simcase`: **Studio 3D 따라하기의 점검이 닫히지 않은 HTML 주석과, 예상과 다른 수의 인용을 담은 절에서 실패합니다.** 떠도는 `<!--`가 그 뒤의 모든 줄을 인용 검사에서 가렸기 때문에, 점검은 그 뒤를 하나도 확인하지 않고도 실패가 없다고 보고했습니다. 이제 검사는 닫히지 않은 주석이 열린 줄을 말하고, 절마다 인용 수(13, 19, 11, 10, 6, 19, 7)를 확인합니다. 이 점검에 실패한 페이지는 브라우저 단계를 시작하기 전에 보고합니다. [따라하기](packages/simcase/studio_3d_tutorial.md).
