# Added

## English

- `galerkin`: **porous electrodes** in `galerkin.electrochemistry`.
  - **The model.** `porous_regions={region: PorousElectrode(...)}` gives a mesh region a solid phase, of potential φ₁ on its nodes, and a volumetric reaction a i_n with η = φ₁ − φ − U. The kinetics are stage 1's Butler–Volmer or linear forms.
    - The solid takes a prescribed potential on a current collector (`prescribed_electrode_potential`) and is insulated elsewhere.
    - The porosity multiplies the storage term. The effective-transport factor ε/τ is given directly and multiplies every diffusivity; `PorousMedium` does only this, for a separator matrix.
  - **New inputs.** The electrolyte conductivity may be given per region. Also accepted: an inward current density, volumetric current sources and callback potentials.
  - **New results.** `electrode_potential` and `faradaic_current_per_depth`. `ElectrodeReaction.electrode_potential` is now optional; it is still required on an edge electrode.
  - **Method.** The potential rows evaluate K φ on element differences, so the boundary currents balance to about 1e-11 even when the potential carries an offset.
  - **Validation.** Six cases were registered before the code, all met with orders 2.00 (L2) and 1.00 (H1), and six injected faults were all caught. The references are closed forms derived for the validation (cosh/sinh, the Tafel tan profile, a separator in series, diffusion in series) and two manufactured fields, one of them with three ions.

  `physmat` adds `porosity`, `effective_transport_factor`, `specific_interfacial_area`, `current_source_density` and `faradaic_current_per_depth`, and a `prescribed_` role for `electrode_potential`. [2D electrochemical current distributions](docs/packages/galerkin/electrochemistry.md).

## 한국어

- `galerkin`: `galerkin.electrochemistry`의 **다공성 전극**.
  - **모형.** `porous_regions={영역: PorousElectrode(...)}`는 메시 영역에 절점의 전위 φ₁인 고체상과 부피 반응 a i_n(η = φ₁ − φ − U)을 줍니다. 반응식은 1단계의 Butler–Volmer 또는 선형 꼴입니다.
    - 고체는 집전체에서 지정 전위(`prescribed_electrode_potential`)를 받고, 다른 곳은 절연입니다.
    - 기공률은 저장 항에 곱해집니다. 유효 수송 계수 ε/τ는 직접 주며 모든 확산 계수에 곱해집니다. `PorousMedium`은 분리막 기질을 위해 이것만 합니다.
  - **새 입력.** 전해질 전도도를 영역마다 줄 수 있습니다. 들어오는 전류 밀도, 부피 전류원, 콜백 전위도 받습니다.
  - **새 결과.** `electrode_potential`과 `faradaic_current_per_depth`입니다. `ElectrodeReaction.electrode_potential`은 이제 선택이며, 변 전극에서는 여전히 필수입니다.
  - **방법.** 전위 행은 요소 안의 차이로 K φ를 계산하므로, 전위에 오프셋이 있어도 경계 전류가 약 1e-11까지 맞습니다.
  - **검증.** 여섯 사례를 코드보다 먼저 등록했고 모두 충족했습니다. 차수는 L2에서 2.00, H1에서 1.00입니다. 주입한 결함 여섯 개도 모두 잡혔습니다. 기준은 검증을 위해 유도한 닫힌 꼴(cosh/sinh, Tafel tan 분포, 직렬 분리막, 직렬 확산)과 제조해 둘이며, 그중 하나는 이온이 셋입니다.

  `physmat`에 `porosity`, `effective_transport_factor`, `specific_interfacial_area`, `current_source_density`, `faradaic_current_per_depth`를 더하고 `electrode_potential`에 `prescribed_` 역할을 더합니다. [2D 전기화학 전류 분포](packages/galerkin/electrochemistry.md).
