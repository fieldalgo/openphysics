# Fixed

## English

- CI: **the Studio browser checks start the browser again when its blank page does not answer.** The launch helper took a listed page as a started browser. On 2026-12-22 Chrome on macOS listed its page after 0.8 s and then left the first `Page.enable` without an answer for 60 s, before any Studio page was loaded. The helper now also waits for the blank page's answers to its first commands and counts their absence as a failed launch: one relaunch, then the check fails, as before. [Development guide](docs/development.md#environment).

## 한국어

- CI: **브라우저의 빈 페이지가 답하지 않으면 Studio 브라우저 검사가 브라우저를 다시 띄웁니다.** 실행 도우미는 페이지가 나열되면 브라우저가 시작된 것으로 보았습니다. 2026-12-22 macOS의 Chrome이 0.8초 만에 페이지를 나열한 뒤, Studio 페이지를 열기도 전에 첫 `Page.enable`에 60초 동안 답하지 않았습니다. 이제 도우미는 빈 페이지가 첫 명령들에 답하는 것까지 기다리고, 답이 없으면 실행 실패로 셉니다. 전과 같이 한 번만 다시 띄우고, 또 실패하면 검사가 실패합니다. [개발 안내](development.md#환경).
