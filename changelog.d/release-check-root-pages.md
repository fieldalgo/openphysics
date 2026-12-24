# Fixed

## English

- **Release check.** With `--tag`, `tools/check_release_version.py` also reads the Markdown pages of the repository root and more wordings that say the release has yet to reach PyPI, across line breaks. It missed the root README and the architecture page.

## 한국어

- **릴리스 검사.** `--tag`를 주면 `tools/check_release_version.py`가 저장소 루트의 Markdown 문서도 읽고, 릴리스가 PyPI에 올라가지 않았다는 다른 표현도 줄이 나뉘어 있든 아니든 찾습니다. 전에는 저장소 첫 화면의 README와 구조 문서를 놓쳤습니다.
