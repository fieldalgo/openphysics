# Added

## English

- The CAD worker wheel carries a CycloneDX SBOM in `.dist-info/sboms`, as the
  meshloom wheels do: every statically linked crate with its Cargo.lock SHA-256,
  SolidCraft's and solidcore's crates, and the Rust standard library.
  tools/studio_cad/build_worker_notices.py writes it beside the notices with no
  time, serial number or local path, so the same pin and toolchain give the same
  bytes, and the wheel check requires it to list exactly the notices' components
  under the same licenses. The executable is unchanged.

## 한국어

- CAD 작업기 휠이 meshloom 휠처럼 `.dist-info/sboms`에 CycloneDX SBOM을 담습니다.
  정적으로 링크되는 모든 크레이트(Cargo.lock의 SHA-256 포함), SolidCraft와
  solidcore의 크레이트, Rust 표준 라이브러리가 들어 있습니다.
  tools/studio_cad/build_worker_notices.py가 고지 옆에 시각·일련번호·로컬 경로 없이
  써서 같은 고정과 툴체인이면 바이트가 같고, 휠 검사는 이것이 고지의 구성 요소를
  같은 라이선스로 정확히 나열할 것을 요구합니다. 실행 파일은 바뀌지 않습니다.
