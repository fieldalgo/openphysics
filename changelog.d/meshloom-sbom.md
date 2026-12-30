# Changed

## English

- meshloom's wheels carry a CycloneDX SBOM that lists the Rust standard library
  besides the linked crates, as the CAD worker's does, in place of the one
  maturin generated. tools/build_meshloom_notices.py writes it beside the
  notices with no time, serial number or local path, so the same Cargo.lock and
  toolchain give the same bytes, and the wheel check requires it to match the
  checkout and to list exactly the notices' components under the same licenses.
  The compiled kernel is unchanged.

## 한국어

- meshloom 휠이 maturin이 만들던 SBOM 대신, CAD 작업기처럼 링크되는 crate와 함께
  Rust 표준 라이브러리도 적은 CycloneDX SBOM을 담습니다.
  tools/build_meshloom_notices.py가 고지 옆에 시각·일련번호·로컬 경로 없이 써서 같은
  Cargo.lock과 툴체인이면 바이트가 같고, 휠 검사는 그것이 체크아웃과 같고 고지의 구성
  요소를 같은 라이선스로 정확히 나열할 것을 요구합니다. 컴파일된 커널은 바뀌지 않습니다.
