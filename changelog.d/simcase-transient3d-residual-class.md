# Changed

## English

- `simcase`: **`thermal.transient3d` gives `E-CONTRACT`, not `E-DOMAIN`, for galerkin's "transient heat solve failed the free residual tolerance on interval <i>".** A sentence is `E-DOMAIN` only when a test reaches it through the real solver. The one input that did, a 1e-300 W/m³ source, now runs, because galerkin floors that test's scale at the smallest normal double. The sentence is still refused at `physics.<n>`, in the `E-CONTRACT` words (*physics.<n>: the thermal.transient3d solve cannot use these inputs (…).*). [3D transient heat](docs/packages/simcase/thermal_transient3d.md).

## 한국어

- `simcase`: **`thermal.transient3d`는 galerkin의 "transient heat solve failed the free residual tolerance on interval <i>"를 `E-DOMAIN`이 아니라 `E-CONTRACT`로 냅니다.** 시험이 실제 해석기로 그 문장에 이를 때만 `E-DOMAIN`입니다. 그렇게 이르던 유일한 입력인 1e-300 W/m³ 열원은 이제 풀립니다. galerkin이 그 검사의 척도에 가장 작은 정규 double의 하한을 두기 때문입니다. 그 문장은 여전히 `physics.<n>`에서 `E-CONTRACT`의 문구(*physics.<n>: the thermal.transient3d solve cannot use these inputs (…).*)로 거부합니다. [3D 과도 열](packages/simcase/thermal_transient3d.md).
