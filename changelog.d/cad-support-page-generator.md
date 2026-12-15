# Added

## English

- Tools: **`tools/cad_support_page.py` writes the "Supported scale and accuracy" section of the Studio CAD support page from a case inventory.** Every number is copied from a registered case or a recorded run named with its file and commit, a study with no registered case says so, and `--check` fails when the English or Korean page differs; the inventory itself lands with the acceptance cases.

## 한국어

- 도구: **`tools/cad_support_page.py`가 사례 목록에서 Studio CAD 지원 쪽의 "지원하는 규모와 정확도" 절을 씁니다.** 모든 수는 파일과 커밋으로 밝힌 등록 사례나 기록된 실행에서 옮기며, 등록된 사례가 없는 스터디는 그렇다고 적고, `--check`는 영어나 한국어 쪽이 다르면 실패합니다. 목록 자체는 수용 사례와 함께 들어옵니다.
