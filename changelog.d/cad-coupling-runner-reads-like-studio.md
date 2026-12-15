# Changed

## English

- `simcase`: **The CAD coupling runner checks a refused version 14 document the way Studio opens it.** Its Studio side now calls `readCadDocument`, which upgrades an older document before validating it, instead of validating it as the current version 15. Every refusal case still expects the same code and path from Studio and the server. [CAD part acceptance](docs/packages/simcase/cad_part_acceptance.md).

## 한국어

- `simcase`: **CAD 연성 러너가 거부되는 버전 14 문서를 Studio가 여는 방식대로 검사합니다.** Studio 쪽 검사가 문서를 현재 버전 15로 바로 검증하는 대신, 옛 문서를 올린 뒤 검증하는 `readCadDocument`를 부릅니다. 모든 거부 사례는 Studio와 서버에서 여전히 같은 코드와 경로를 기대합니다. [CAD 부품 인수](packages/simcase/cad_part_acceptance.md).
