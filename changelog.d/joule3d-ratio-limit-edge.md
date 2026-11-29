# Fixed

## English

- `simcase`: the named conductivity-ratio refusal of `joule.steady3d` and `joule.transient3d` now also applies to a ratio of exactly 1e6 by its inputs. 10 / 1e-5 S/m is 999999.9999999999 in floating point, so it fell below the limit and reached the caller as a bare `ValueError`. The comparison now has a relative slack of 1e-9. [Steady Joule heating in 3D](docs/packages/simcase/joule_steady3d.md#validation).

## 한국어

- `simcase`: `joule.steady3d`와 `joule.transient3d`의 이름 붙은 전도도 비 거부가 입력으로 정확히 1e6인 비에도 적용됩니다. 10 / 1e-5 S/m는 부동소수점으로 999999.9999999999여서 한계 아래로 떨어졌고, 맨 `ValueError`로 호출자에게 갔습니다. 이제 비교에 상대 여유 1e-9를 둡니다. [3D 정상 Joule 가열](packages/simcase/joule_steady3d.md#검증).
