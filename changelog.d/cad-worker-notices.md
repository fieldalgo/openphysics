# Added

## English

- Studio CAD: `tools/studio_cad/THIRD_PARTY_NOTICES` lists the third-party code the optional CAD worker statically links: SolidCraft v0.55.0 and solidcore (with solidcore's NOTICE, which carries NVIDIA's USD BRep notice, verbatim), every Rust crate they link on Linux, macOS and Windows, and the Rust standard library, each with its license texts. `tools/studio_cad/build_worker_notices.py` writes it from the pinned SolidCraft checkout and refuses a component without a permissive license choice; the CI job that builds the worker checks it with `--check`.

## 한국어

- Studio CAD: `tools/studio_cad/THIRD_PARTY_NOTICES`가 선택 기능인 CAD 작업기가 정적으로 링크하는 제3자 코드를 나열합니다. SolidCraft v0.55.0과 solidcore(NVIDIA USD BRep 고지를 담은 solidcore NOTICE를 원문 그대로), 이들이 Linux·macOS·Windows에서 링크하는 모든 Rust 크레이트, Rust 표준 라이브러리이며, 각각 라이선스 전문과 함께 적습니다. `tools/studio_cad/build_worker_notices.py`가 고정된 SolidCraft 체크아웃에서 이 파일을 쓰고, 허용 라이선스를 고를 수 없는 구성 요소가 있으면 거부합니다. 작업기를 빌드하는 CI 작업이 `--check`로 검사합니다.
