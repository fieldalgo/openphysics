# Changed

## English

- `simcase` Studio: **A byte cap on held 3D load paths.** The finished 3D runs of plasticity, large deformation and frictional contact (a history per load factor) now hold at most 512 MiB of server memory together; the oldest are freed first and the newest is always kept. Before, up to ten such runs were held whatever their size. A freed run behaves like one past the newest ten: its record stays on the page, and another load step, a cut, a probe or an export asks for a recompute. [Studio 3D](docs/packages/simcase/studio_3d.md).

## 한국어

- `simcase` Studio: **보관하는 3D 하중 경로의 바이트 상한.** 소성, 대변형, 마찰 접촉의 끝난 3D 실행(하중 계수마다 이력)이 이제 서버 메모리를 모두 합해 512 MiB까지만 차지합니다. 가장 오래된 것부터 버리고 가장 새 것은 늘 남깁니다. 전에는 크기와 상관없이 이런 실행을 열 개까지 두었습니다. 버린 실행은 최신 10개 밖으로 밀린 실행처럼 동작합니다: 기록은 페이지에 남고, 다른 하중 단계, 단면, 탐침, 내보내기는 다시 계산하라고 합니다. [Studio 3D](packages/simcase/studio_3d.md).
