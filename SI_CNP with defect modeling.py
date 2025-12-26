#나노파티클 결함 모델링링
from ase.build import bulk
from ase import Atoms
from ase.io import write
import numpy as np
import random

# 기본 설정
lattice_constant = 3.615  # Cu FCC 격자 상수 (Å)
cutoff_radius = 20.0  # 클러스터 반지름 (Å, 직경 2nm)
simulation_box_size = 200.0  # 시뮬레이션 박스 크기 (Å)

# FCC 벌크 생성 (더 큰 크기로 확장)
fcc_bulk = bulk("Cu", "fcc", a=lattice_constant, cubic=True) * (30, 30, 30)

# 벌크의 중심 좌표 계산
bulk_center = fcc_bulk.get_positions().mean(axis=0)

# 구형 클러스터 만들기
positions = []
symbols = []
for atom in fcc_bulk:
    x, y, z = atom.position
    # 벌크 중심에서의 거리 계산
    distance = ((x - bulk_center[0])**2 + (y - bulk_center[1])**2 + (z - bulk_center[2])**2)**0.5
    # 원자 포함 조건: 반지름 안에 있는 경우만
    if distance <= cutoff_radius:
        positions.append([x, y, z])
        symbols.append("Cu")

# Atoms 객체 생성
cluster = Atoms(symbols=symbols, positions=positions)

# 시뮬레이션 박스 설정
cluster.center(vacuum=simulation_box_size / 2 - cutoff_radius)

# 클러스터 중심 계산
cluster_center = cluster.get_positions().mean(axis=0)
positions = cluster.get_positions()

# 중심으로부터 거리 계산
distances = np.linalg.norm(positions - cluster_center, axis=1)

# 표면 및 내부 원자 분리
surface_threshold = 0.85 * cutoff_radius  # 표면 정의 기준 (85% 이상의 거리)
surface_mask = distances >= surface_threshold
internal_mask = distances < surface_threshold

# 내부 원자 인덱스 및 표면 원자 인덱스
internal_indices = np.where(internal_mask)[0]
surface_indices = np.where(surface_mask)[0]

# 내부 원자 중 2% 제거
num_to_remove = int(0.02 * len(internal_indices))  # 10% 계산
indices_to_remove = random.sample(list(internal_indices), num_to_remove)

# 남아있는 원자 인덱스
remaining_indices = np.setdiff1d(range(len(cluster)), indices_to_remove)

# 결함이 적용된 클러스터 생성
defected_cluster = cluster[remaining_indices]

# XYZ 파일로 저장
output_filename = "defect4_2%.xyz"
write(output_filename, defected_cluster)

# 결과 출력
print(f"Original number of atoms: {len(cluster)}")
print(f"Number of atoms after defect4_2% defect removal: {len(defected_cluster)}")
print(f"Defected cluster saved to {output_filename}")
