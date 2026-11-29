# Changed

## English

- `simcase`: `joule.steady3d` no longer has a named refusal for a Joule heat too small for the heat balance check. After the galerkin heat-balance fix, no document is known to fail that check: a uniform 1e-12 S/m stack (about 4e-14 W of Joule heat near 300 K) runs with its power balance within the JH5 bound (measured 3.3e-15). A regression test covers that stack. A second test, with a stubbed failure, checks that a heat balance failure still reaches the caller as galerkin's `ValueError` naming the physics entry. [Steady Joule heating in 3D](docs/packages/simcase/joule_steady3d.md#validation).

## 한국어

- `simcase`: `joule.steady3d`에서 열 수지 검사에 너무 작은 Joule 열에 대한 이름 붙은 거부를 없앱니다. galerkin 열 수지 수정 뒤 그 검사에 실패하는 문서는 알려진 것이 없습니다. 모두 1e-12 S/m인 층(300 K 근처에서 Joule 열 약 4e-14 W)이 실행되고 전력 수지가 JH5 기준 안에 있습니다(측정 3.3e-15). 회귀 검사가 그 층을 보고, 다른 검사는 열 수지 실패를 대체해 두고 그것이 여전히 물리 항목을 밝힌 galerkin의 `ValueError`로 호출자에게 전달되는지 봅니다. [3D 정상 Joule 가열](packages/simcase/joule_steady3d.md#검증).
