# Added

## English

- `simcase`: **Pre-registered acceptance cases for CAD coupled physics (stage 7b).** Before version 14 is written, 19 cases fix what temperature tables and coupled solves must do: an insulated bar with a linear electrical conductivity against backward Euler's exact recursion and its closed form, a steady bar held at both ends against its first integral at second order in the mesh size, free and clamped bars with tables of thermal expansion and Young's modulus against exact integrals and a closed-form force, uniform heating with thermoelastic coupling of a free body (as uncoupled) and a held one (with the capacity at constant strain), a column in uniaxial strain against the slab series with the coupled capacity, an assembly and a three-field case, records identical to version 13 without a table, and the refusals for tables, temperatures outside them, convergence (including a free body at the default relaxation) and capacity. A corpus test recomputes every expected value from an independent oracle.

## 한국어

- `simcase`: **CAD 연성 물리(7b단계)의 수용 사례를 미리 등록했습니다.** 버전 14를 작성하기 전에 19개 사례로 온도 표와 연성 풀이가 해야 할 일을 정합니다: 전기 전도율이 선형인 단열 막대는 후진 오일러의 정확한 점화식과 닫힌 형식에, 양 끝을 잡은 정상 막대는 1차 적분에 메시 크기 2차로, 열팽창과 영률 표를 가진 자유·고정 막대는 정확한 적분과 닫힌 형식 힘에, 열탄성 연성의 고른 가열은 자유 바디(연성 없을 때처럼)와 잡힌 바디(일정 변형 열용량)로, 일축 변형 기둥은 연성 열용량의 평판 급수에 맞춥니다. 조립체와 세 장 사례, 표가 없을 때 버전 13과 같은 기록, 표·표 밖 온도·수렴·열용량 거부도 있습니다. 코퍼스 테스트가 모든 기대값을 독립 오라클로 다시 계산합니다.
