# Added

## English

- `em.transient_eddy2d`: **a `circuit` block** joins the coils, conductors and planar stranded windings to resistors, inductors, capacitors, voltage and current sources, diodes and timed switches at named nodes, solved together with the field by `galerkin.circuit_eddy_current`. New: `windings` on planar components, currents, voltages, powers and stored energies of every element, node potentials and flux linkages, and an example, a capacitor discharged into a coil over a copper plate. Documents without a circuit keep every byte of their results. A switch that leaves a current without a path is refused (`E-INTERRUPTED-CURRENT`), and a diode that follows the time step is named (`W-DIODE-CHATTER`), as is an element whose current or voltage follows the step after a jump (`W-CIRCUIT-IMPULSE`). Studio does not run a circuit yet. Documents now read `inductance`, and `capacitance` in pF, nF, uF and F. [2D transient eddy currents](docs/packages/simcase/em_transient_eddy2d.md#circuit).

## 한국어

- `em.transient_eddy2d`: **`circuit` 블록**이 코일, 도체, 평면 연선 권선을 이름 붙인 절점에서 저항, 인덕터, 콘덴서, 전압원, 전류원, 다이오드, 시각이 정해진 스위치와 잇고, `galerkin.circuit_eddy_current`가 자기장과 함께 풉니다. 평면 구성 요소의 `windings`, 소자마다의 전류·전압·전력·저장 에너지, 절점 전위와 쇄교 자속, 그리고 콘덴서를 구리판 위의 코일에 방전하는 예제가 새로 들어갑니다. 회로가 없는 문서의 결과는 바이트까지 그대로입니다. 전류의 길을 끊는 스위치는 거부하고(`E-INTERRUPTED-CURRENT`), 시간 단계를 따라 바뀌는 다이오드를 알립니다(`W-DIODE-CHATTER`). 한 단계 안의 뜀 때문에 전류나 전압이 단계를 따르는 소자도 알립니다(`W-CIRCUIT-IMPULSE`). Studio는 아직 회로를 실행하지 않습니다. 이제 문서에서 `inductance`와 pF, nF, uF, F의 `capacitance`를 읽습니다. [2D 과도 와전류](packages/simcase/em_transient_eddy2d.md#회로).
