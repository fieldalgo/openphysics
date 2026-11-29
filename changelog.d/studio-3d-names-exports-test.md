# Changed

## English

- `simcase` tests: **the Studio 3D Names panel test checks the module's exports.** `assert.equal(M.NAMES_ANY, undefined)` passed for any module without that export, including one that failed to load its words. The test now lists the module's exports, requires the panel's (`namesPanel`, `OWN_NAMES_HEAD`, `SHARED_NAMES_HEAD`, `NO_OWN_NAME`) and checks that no export is `NAMES_ANY` or holds the old *Any of these names* words. Studio behaves as before. [3D models](docs/packages/simcase/workspace.md#3d-models-experimental).

## 한국어

- `simcase` 테스트: **Studio 3D Names 패널 테스트가 모듈의 내보내기를 확인합니다.** `assert.equal(M.NAMES_ANY, undefined)`는 그 내보내기가 없는 어떤 모듈에서도, 글을 읽어 오지 못한 모듈에서도 통과했습니다. 이제 테스트는 모듈의 내보내기를 나열해 패널의 것(`namesPanel`, `OWN_NAMES_HEAD`, `SHARED_NAMES_HEAD`, `NO_OWN_NAME`)을 요구하고, `NAMES_ANY`이거나 옛 *Any of these names* 글을 담은 내보내기가 없는지 확인합니다. Studio의 동작은 그대로입니다. [3D 모델](packages/simcase/workspace.md#3d-모델실험적).
