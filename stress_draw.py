import numpy as np
import pandas as pd
from scipy.spatial import KDTree
import os


def read_lammps_dump(filepath):
    """读取LAMMPS dump文件"""
    with open(filepath, 'r') as f:
        lines = f.readlines()

    # 查找数据开始位置
    for i, line in enumerate(lines):
        if 'ITEM: ATOMS' in line:
            headers = line.strip().split()[2:]
            start_idx = i + 1
            break

    # 读取原子数据
    positions, stresses = [], []
    for line in lines[start_idx:]:
        if not line.strip():
            continue
        data = line.strip().split()
        if len(data) < len(headers):
            continue

        header_dict = dict(zip(headers, range(len(headers))))

        # 提取坐标
        positions.append([float(data[header_dict['x']]),
                          float(data[header_dict['y']]),
                          float(data[header_dict['z']])])

        # 提取应力
        # try:
        #     s_xy = float(data[header_dict['v_stressxy']])
        #     s_xz = float(data[header_dict['v_stressxz']])
        #     s_yz = float(data[header_dict['v_stressyz']])
        #     stresses.append([0.0, s_xy, s_xz, 0.0, s_yz, 0.0])
        # except:
        #     stresses.append
        try:
            # 提取所有6个应力分量
            s_xx = float(data[header_dict.get('v_sxx', header_dict.get('v_stressxx', 0))])
            s_yy = float(data[header_dict.get('v_syy', header_dict.get('v_stressyy', 0))])
            s_zz = float(data[header_dict.get('v_szz', header_dict.get('v_stresszz', 0))])
            s_xy = float(data[header_dict.get('v_sxy', header_dict.get('v_stressxy', 0))])
            s_xz = float(data[header_dict.get('v_sxz', header_dict.get('v_stressxz', 0))])
            s_yz = float(data[header_dict.get('v_syz', header_dict.get('v_stressyz', 0))])
            stresses.append([s_xx, s_xy, s_xz, s_yy, s_yz, s_zz])
        except:
            stresses.append([0.0, 0.0, 0.0, 0.0, 0.0, 0.0])

    return np.array(positions), np.array(stresses)


def calculate_grid_points(positions, dy=5.0, dz=5.0):
    """生成网格点，固定间隔0.5，自动计算网格数量覆盖整个原子范围"""
    # 获取y和z的范围
    y_min, y_max = np.min(positions[:, 1]), np.max(positions[:, 1])
    z_min, z_max = np.min(positions[:, 2]), np.max(positions[:, 2])

    # 计算网格数量（确保覆盖整个范围）
    ny = int(np.ceil((y_max - y_min) / dy)) + 1
    nz = int(np.ceil((z_max - z_min) / dz)) + 1

    # 从最小值开始
    y_start = y_min
    z_start = z_min

    points, indices = [], []
    for iy in range(ny):
        for iz in range(nz):
            y = y_start + iy * dy
            z = z_start + iz * dz
            # 只保留在原子范围内的点（可选）
            # if y <= y_max + 0.1 and z <= z_max + 0.1:
            points.append([y, z])
            indices.append((iy, iz))

    y_actual_max = y_start + (ny - 1) * dy
    z_actual_max = z_start + (nz - 1) * dz

    print(f"Y范围: 原子[{y_min:.2f}, {y_max:.2f}], 网格[{y_start:.2f}, {y_actual_max:.2f}]")
    print(f"Z范围: 原子[{z_min:.2f}, {z_max:.2f}], 网格[{z_start:.2f}, {z_actual_max:.2f}]")
    print(f"Y方向长度: {y_max - y_min:.2f}, 网格数: {ny}, 间距: {dy}")
    print(f"Z方向长度: {z_max - z_min:.2f}, 网格数: {nz}, 间距: {dz}")
    print(f"网格点总数: {ny}×{nz} = {ny * nz}")

    return np.array(points), indices, (y_min, y_max, z_min, z_max), (ny, nz)


def calculate_stress_at_grid(positions, stresses, grid_points, cutoff=3.0):
    """计算网格点应力（反距离加权平均）"""
    N = len(grid_points)
    grid_stresses = np.zeros((N, 6))

    # 使用KD树加速搜索
    atom_yz = positions[:, 1:3]
    tree = KDTree(atom_yz)

    for i, point in enumerate(grid_points):
        # 搜索附近的原子
        indices = tree.query_ball_point(point, cutoff)
        if indices:
            # 计算距离
            distances = np.linalg.norm(atom_yz[indices] - point, axis=1)
            distances = np.maximum(distances, 1e-10)

            # 反距离加权平均
            weights = 1.0 / distances
            total_weight = np.sum(weights)

            if total_weight > 0:
                weights = weights / total_weight
                for j in range(6):
                    grid_stresses[i, j] = np.sum(stresses[indices, j] * weights)

    return grid_stresses


def save_to_excel(grid_points, indices, grid_stresses, output_file):
    """保存结果到Excel"""
    # 准备数据
    data = {
        'point_id': range(1, len(grid_points) + 1),
        'y': grid_points[:, 0],
        'z': grid_points[:, 1],
        'y_index': [idx[0] for idx in indices],
        'z_index': [idx[1] for idx in indices]
    }

    # 添加应力分量
    stress_names = ['s_xx', 's_xy', 's_xz', 's_yy', 's_yz', 's_zz']
    for i, name in enumerate(stress_names):
        data[name] = grid_stresses[:, i]

    # 保存为Excel
    df = pd.DataFrame(data)
    df.to_excel(output_file, index=False)
    return df


def save_summary(df, output_dir, ranges=None, grid_shape=None):
    """保存汇总统计"""
    summary_file = os.path.join(output_dir, 'stress_summary.txt')
    with open(summary_file, 'w') as f:
        f.write("=== 应力分布统计汇总 ===\n\n")
        f.write(f"总网格点数: {len(df)}\n")

        if ranges:
            y_min, y_max, z_min, z_max = ranges
            f.write(f"Y方向原子范围: [{y_min:.2f}, {y_max:.2f}]\n")
            f.write(f"Z方向原子范围: [{z_min:.2f}, {z_max:.2f}]\n")

        f.write(f"Y方向网格范围: [{df['y'].min():.2f}, {df['y'].max():.2f}]\n")
        f.write(f"Z方向网格范围: [{df['z'].min():.2f}, {df['z'].max():.2f}]\n")

        if grid_shape:
            ny, nz = grid_shape
            f.write(f"Y方向网格数: {ny}, 间距: 0.5\n")
            f.write(f"Z方向网格数: {nz}, 间距: 0.5\n\n")
        else:
            f.write(f"Y方向网格数: {len(df['y'].unique())}, 间距: 0.5\n")
            f.write(f"Z方向网格数: {len(df['z'].unique())}, 间距: 0.5\n\n")

        stress_names = ['s_xx', 's_xy', 's_xz', 's_yy', 's_yz', 's_zz']
        f.write("应力分量统计:\n")
        for name in stress_names:
            f.write(f"{name}: min={df[name].min():.4f}, max={df[name].max():.4f}, mean={df[name].mean():.4f}\n")

        # 添加非零应力点统计
        f.write("\n非零应力点统计:\n")
        for name in stress_names:
            non_zero = (df[name] != 0).sum()
            percentage = non_zero / len(df) * 100
            f.write(f"{name}: {non_zero} 个点 ({percentage:.2f}%)\n")


def main():
    """主程序"""
    # 1. 读取文件
    dump_file = r"J:\MDprograms\atomsk\stress\4dis\Cu\sigma3\dump.shear_stress.170000"
    file_dir = os.path.dirname(dump_file)

    print("正在读取LAMMPS数据...")
    positions, stresses = read_lammps_dump(dump_file)
    print(f"读取完成: {len(positions)} 个原子")

    # 2. 生成网格（固定间隔0.5，自动计算网格数量）
    print("生成网格点（间距0.5，覆盖整个原子范围）...")
    grid_points, indices, ranges, grid_shape = calculate_grid_points(positions)
    print(f"生成 {len(grid_points)} 个网格点")

    # 3. 计算应力
    print("计算网格点应力...")
    grid_stresses = calculate_stress_at_grid(positions, stresses, grid_points)

    # 4. 保存结果到相同文件夹
    print("保存结果...")
    excel_file = os.path.join(file_dir, 'stress_distribution_170000.xlsx')
    df = save_to_excel(grid_points, indices, grid_stresses, excel_file)

    # 5. 保存汇总统计
    save_summary(df, file_dir, ranges, grid_shape)

    # 6. 打印结果
    print(f"\n计算完成！")
    print(f"输出文件位置: {file_dir}")
    print(f"1. Excel文件: {excel_file}")
    print(f"2. 汇总文件: {os.path.join(file_dir, 'stress_summary_0.5grid.txt')}")

    # 7. 打印网格信息
    ny, nz = grid_shape
    print(f"\n网格信息:")
    print(f"Y方向: {ny} 个点, 范围 [{df['y'].min():.2f}, {df['y'].max():.2f}], 间距 0.5")
    print(f"Z方向: {nz} 个点, 范围 [{df['z'].min():.2f}, {df['z'].max():.2f}], 间距 0.5")

    # 显示前5个点的数据
    print(f"\n前5个网格点的应力数据:")
    print(df.head().to_string(index=False))


if __name__ == "__main__":
    main()