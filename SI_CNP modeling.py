#나노파티클 cu 모델링링
from ase.build import bulk
from ase import Atoms
from ase.io import write
import numpy as np

# 기본 설정
lattice_constant = 3.615  # Cu FCC 격자 상수 (Å)
cutoff_radius = 10.5  # 2nm 지름에 해당하는 반지름 (10Å)
simulation_box_size = 200.0  # 시뮬레이션 박스 크기 (nm -> Å)

# FCC 벌크 생성 (더 큰 크기로 확장)
fcc_bulk = bulk("Cu", "fcc", a=lattice_constant, cubic=True) * (50, 50, 50)

# 벌크의 중심 좌표 계산
bulk_positions = fcc_bulk.get_positions()
bulk_center = bulk_positions.mean(axis=0)

# 구형 클러스터 만들기
positions = []
symbols = []
for atom in fcc_bulk:
    x, y, z = atom.position
    # 중심에서의 거리 계산
    distance = np.sqrt((x - bulk_center[0])**2 + (y - bulk_center[1])**2 + (z - bulk_center[2])**2)
    # 반지름 조건 만족하는 원자만 포함
    if distance <= cutoff_radius:
        positions.append([x, y, z])
        symbols.append("Cu")

# Atoms 객체 생성
cluster = Atoms(symbols=symbols, positions=positions)

# 시뮬레이션 박스 설정
cluster.center(vacuum=simulation_box_size / 2 - cutoff_radius)

# XYZ 파일로 저장
output_filename = "CNP_2nm.xyz"
write(output_filename, cluster)

# 결과 출력
print(f"Number of atoms in the 2nm Cu cluster: {len(cluster)}")
print(f"Cluster saved to {output_filename}")
