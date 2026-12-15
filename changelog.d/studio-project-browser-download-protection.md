# Fixed

## English

- Studio browser checks: **the project browser check starts Chrome without download protection.** On Windows, the installed consumers check twice lost `design-ab.json` after every byte had been received: Chrome canceled the download while it showed "Scanning for malware…", with no reason given. The check's Chrome now starts with `--safebrowsing-disable-download-protection`; the files it downloads are Studio's own project files from 127.0.0.1. The step still waits once, 30 s, with no retry.

## 한국어

- Studio 브라우저 검사: **프로젝트 브라우저 검사가 다운로드 보호 없이 Chrome을 시작합니다.** Windows 설치본 consumers 검사에서 `design-ab.json`의 바이트를 모두 받은 뒤 Chrome이 "Scanning for malware…"를 보이는 동안 이유 없이 다운로드를 취소한 일이 두 번 있었습니다. 이제 검사의 Chrome은 `--safebrowsing-disable-download-protection`으로 시작합니다. 내려받는 파일은 127.0.0.1에서 오는 Studio 자신의 프로젝트 파일입니다. 단계는 여전히 30초 한 번 기다리고 재시도하지 않습니다.
