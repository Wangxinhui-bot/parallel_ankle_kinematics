//已知脚踝驱动上下两个电机的位置，求脚踝pitch&roll
void ankle_kinematics(double theta_upper, double theta_lower, double &theta_p, double &theta_r){
    double d1 = 0.038015;

    double d2 = 0.025;
    double L1 = 0.025;

    double h1 = 0.122;
    double a1 = 0.122;

    double h2 = 0.07;
    double a2 = 0.07;

    a2 = h2;
    a1 = h1;
    d2 = L1;

    double D_L = 2 * d1 * d2;
    double E_L = 2 * L1 * d1 * sin(theta_lower) - 2 * d1 * h2;
    double F_L = 2 * d2 * L1 * sin(theta_lower) - 2 * d2 * h2;
    double G_L = 2 * d1 * d1;
    double H_L = 2 * d2 * L1 * cos(theta_lower);
    double I_L = L1 * L1 + h2 * h2 + 2 * d1 * d1 + d2 * d2 - a2 * a2 - 2 * h2 * L1 * sin(theta_lower);
    double D_R = D_L;
    double E_R = 2 * L1 * d1 * sin(theta_upper) + 2 * d1 * h1;
    double F_R = 2 * d2 * L1 * sin(theta_upper) + 2 * d2 * h1;
    double G_R = G_L;
    double H_R = 2 * d2 * L1 * cos(theta_upper);
    double I_R = L1 * L1 + h1 * h1 + 2 * d1 * d1 + d2 * d2 - a1 * a1 + 2 * h1 * L1 * sin(theta_upper);

    theta_p = 0;
    theta_r = 0;

    int max_iterations = 100;
    double tolerance = 1e-5;

    for (int i = 0; i < max_iterations; ++i) {
        double f1 = -D_L * sin(theta_p) * sin(theta_r) - E_L * sin(theta_r) + F_L * sin(theta_p) - G_L * cos(theta_r) - H_L * cos(theta_p) + I_L;
        double f2 = D_R * sin(theta_p) * sin(theta_r) - E_R * sin(theta_r) - F_R * sin(theta_p) - G_R * cos(theta_r) - H_R * cos(theta_p) + I_R;

        if (fabs(f1) < tolerance && fabs(f2) < tolerance) {
            break;
        }

        double J11 = -D_L * cos(theta_p) * sin(theta_r) + F_L * cos(theta_p) + H_L * sin(theta_p);
        double J12 = -D_L * sin(theta_p) * cos(theta_r) - E_L * cos(theta_r) + G_L * sin(theta_r);
        double J21 = D_R * cos(theta_p) * sin(theta_r) - F_R * cos(theta_p) - H_R * sin(theta_p);
        double J22 = D_R * sin(theta_p) * cos(theta_r) - E_R * cos(theta_r) + G_R * sin(theta_r);

        double det = J11 * J22 - J12 * J21;
        if (fabs(det) < 1e-10) {
            theta_p = 0.0;
            theta_r = 0.0;
            break;
        }

        double J11_inv = J22 / det;
        double J12_inv = -J12 / det;
        double J21_inv = -J21 / det;
        double J22_inv = J11 / det;

        double delta_theta_p = -(J11_inv * f1 + J12_inv * f2);
        double delta_theta_r = -(J21_inv * f1 + J22_inv * f2);

        theta_p = theta_p + delta_theta_p;
        theta_r = theta_r + delta_theta_r;
    }
}

//已知脚踝pitch&roll，求脚踝驱动上下两个电机的位置
void ankle_inverse_kinematics(double theta_p, double theta_r, double &theta_upper, double &theta_lower){
    double d1 = 0.038015;

    double d2 = 0.025;
    double L1 = 0.025;

    double h1 = 0.122;
    double a1 = 0.122;

    double h2 = 0.07;
    double a2 = 0.07;

    a2 = h2;
    a1 = h1;
    d2 = L1;

    double A_L = 2 * d2 * L1 * sin(theta_p) - 2 * L1 * d1 * sin(theta_r) - 2 * h2 * L1;
    double A_R = -2 * d2 * L1 * sin(theta_p) - 2 * L1 * d1 * sin(theta_r) + 2 * h1 * L1;
    double B_L = 2 * d2 * L1 * cos(theta_p);
    double B_R = 2 * d2 * L1 * cos(theta_p);
    double C_L = 2 * d1 * d1 + h2 * h2 - a2 * a2 + L1 * L1 + d2 * d2 - 2 * d1 * d1 * cos(theta_r) + 2 * d1 * h2 * sin(theta_r) - 2 * d2 * h2 * sin(theta_p) - 2 * d1 * d2 * sin(theta_p) * sin(theta_r);
    double C_R = 2 * d1 * d1 + h1 * h1 - a1 * a1 + L1 * L1 + d2 * d2 - 2 * d1 * d1 * cos(theta_r) - 2 * d1 * h1 * sin(theta_r) - 2 * d2 * h1 * sin(theta_p) + 2 * d1 * d2 * sin(theta_p) * sin(theta_r);

    double Len_L = A_L * A_L - C_L * C_L + B_L * B_L;
    double Len_R = A_R * A_R - C_R * C_R + B_R * B_R;

    if (Len_L > 0 && Len_R > 0) {
        theta_lower = 2 * atan((-A_L - sqrt(Len_L)) / (B_L + C_L));
        theta_upper = 2 * atan((-A_R + sqrt(Len_R)) / (B_R + C_R));
    } else {
        theta_upper = 0.0;
        theta_lower = 0.0;
    }
}

//已知脚踝pitch&roll，求脚踝pitch&roll到脚踝驱动上下两个电机的雅克比矩阵
Eigen::Matrix<double, 2, 2> ankle_J_calc(double theta_p, double theta_r){
    double d1 = 0.038015;

    double d2 = 0.025;
    double L1 = 0.025;

    double h1 = 0.122;
    double a1 = 0.122;

    double h2 = 0.07;
    double a2 = 0.07;

    a2 = h2;
    a1 = h1;
    d2 = L1;

    double J[4];

    double J_tmp;
    double J_tmp_tmp;
    double a_tmp;
    double a_tmp_tmp;
    double a_tmp_tmp_tmp;
    double b_J_tmp;
    double b_J_tmp_tmp;
    double b_a_tmp;
    double b_a_tmp_tmp;
    double b_a_tmp_tmp_tmp;
    double c_J_tmp;
    double c_J_tmp_tmp;
    double c_a_tmp;
    double c_a_tmp_tmp;
    double c_a_tmp_tmp_tmp;
    double d_J_tmp_tmp;
    double d_a_tmp;
    double d_a_tmp_tmp;
    double d_a_tmp_tmp_tmp;
    double e_a_tmp;
    double e_a_tmp_tmp;
    double e_a_tmp_tmp_tmp;
    double f_a_tmp;
    double f_a_tmp_tmp;
    double f_a_tmp_tmp_tmp;
    double g_a_tmp;
    double g_a_tmp_tmp;
    double g_a_tmp_tmp_tmp;
    double h_a_tmp;
    double h_a_tmp_tmp_tmp;
    double i_a_tmp;
    double i_a_tmp_tmp_tmp;
    J_tmp_tmp = std::cos(theta_p);
    b_J_tmp_tmp = std::sin(theta_r);
    c_J_tmp_tmp = std::sin(theta_p);
    d_J_tmp_tmp = std::cos(theta_r);
    a_tmp_tmp = 2.0 * L1 * d2;
    b_a_tmp_tmp = 2.0 * L1 * h1;
    c_a_tmp_tmp = a_tmp_tmp * c_J_tmp_tmp;
    a_tmp_tmp_tmp = 2.0 * L1 * d1;
    d_a_tmp_tmp = a_tmp_tmp_tmp * b_J_tmp_tmp;
    a_tmp = (c_a_tmp_tmp - b_a_tmp_tmp) + d_a_tmp_tmp;
    b_a_tmp = 2.0 * (d1 * d1);
    b_a_tmp_tmp_tmp = L1 * L1;
    c_a_tmp_tmp_tmp = d2 * d2;
    d_a_tmp_tmp_tmp = b_a_tmp * d_J_tmp_tmp;
    e_a_tmp_tmp_tmp = 2.0 * d2 * h1;
    f_a_tmp_tmp_tmp = 2.0 * d1 * h1;
    e_a_tmp_tmp = ((((((b_a_tmp_tmp_tmp - a1 * a1) + b_a_tmp) + c_a_tmp_tmp_tmp) +
                    h1 * h1) -
                    d_a_tmp_tmp_tmp) -
                    e_a_tmp_tmp_tmp * c_J_tmp_tmp) -
                    f_a_tmp_tmp_tmp * b_J_tmp_tmp;
    g_a_tmp_tmp_tmp = 2.0 * d1 * d2;
    f_a_tmp_tmp = g_a_tmp_tmp_tmp * c_J_tmp_tmp * b_J_tmp_tmp;
    c_a_tmp = e_a_tmp_tmp + f_a_tmp_tmp;
    a_tmp_tmp *= J_tmp_tmp;
    d_a_tmp = (e_a_tmp_tmp + a_tmp_tmp) + f_a_tmp_tmp;
    e_a_tmp_tmp =
        4.0 * b_a_tmp_tmp_tmp * c_a_tmp_tmp_tmp * (J_tmp_tmp * J_tmp_tmp);
    g_a_tmp_tmp = std::sqrt((a_tmp * a_tmp - c_a_tmp * c_a_tmp) + e_a_tmp_tmp);
    e_a_tmp = ((g_a_tmp_tmp - b_a_tmp_tmp) + c_a_tmp_tmp) + d_a_tmp_tmp;
    b_a_tmp_tmp = 2.0 * L1 * h2;
    f_a_tmp = (b_a_tmp_tmp - c_a_tmp_tmp) + d_a_tmp_tmp;
    h_a_tmp_tmp_tmp = 2.0 * d2 * h2;
    i_a_tmp_tmp_tmp = 2.0 * d1 * h2;
    d_a_tmp_tmp_tmp =
        ((((((b_a_tmp_tmp_tmp - a2 * a2) + b_a_tmp) + c_a_tmp_tmp_tmp) +
            h2 * h2) -
            d_a_tmp_tmp_tmp) -
        h_a_tmp_tmp_tmp * c_J_tmp_tmp) +
        i_a_tmp_tmp_tmp * b_J_tmp_tmp;
    g_a_tmp = d_a_tmp_tmp_tmp - f_a_tmp_tmp;
    h_a_tmp = (d_a_tmp_tmp_tmp + a_tmp_tmp) - f_a_tmp_tmp;
    e_a_tmp_tmp =
        std::sqrt((f_a_tmp * f_a_tmp - g_a_tmp * g_a_tmp) + e_a_tmp_tmp);
    i_a_tmp = ((b_a_tmp_tmp - e_a_tmp_tmp) - c_a_tmp_tmp) + d_a_tmp_tmp;
    J_tmp = e_a_tmp_tmp_tmp * J_tmp_tmp;
    b_J_tmp = g_a_tmp_tmp_tmp * J_tmp_tmp * b_J_tmp_tmp;
    c_J_tmp = d_a_tmp * d_a_tmp;
    d_a_tmp_tmp = 2.0 * g_a_tmp_tmp;
    e_a_tmp_tmp_tmp = e_a_tmp * e_a_tmp / c_J_tmp + 1.0;
    g_a_tmp_tmp = 4.0 * L1 * d2 * J_tmp_tmp;
    b_a_tmp_tmp =
        8.0 * b_a_tmp_tmp_tmp * c_a_tmp_tmp_tmp * J_tmp_tmp * c_J_tmp_tmp;
    J[0] = 2.0 *
            ((((2.0 * (J_tmp - b_J_tmp) * c_a_tmp + g_a_tmp_tmp * a_tmp) -
                b_a_tmp_tmp) /
                d_a_tmp_tmp +
            a_tmp_tmp) /
                d_a_tmp +
            ((J_tmp + c_a_tmp_tmp) - b_J_tmp) * e_a_tmp / c_J_tmp) /
            e_a_tmp_tmp_tmp;
    b_J_tmp_tmp *= b_a_tmp;
    c_J_tmp_tmp *= g_a_tmp_tmp_tmp * d_J_tmp_tmp;
    J_tmp = (b_J_tmp_tmp - f_a_tmp_tmp_tmp * d_J_tmp_tmp) + c_J_tmp_tmp;
    f_a_tmp_tmp = 4.0 * L1 * d1 * d_J_tmp_tmp;
    d_a_tmp_tmp_tmp = a_tmp_tmp_tmp * d_J_tmp_tmp;
    J[2] = -(2.0 * (((2.0 * J_tmp * c_a_tmp - f_a_tmp_tmp * a_tmp) / d_a_tmp_tmp -
                    d_a_tmp_tmp_tmp) /
                        d_a_tmp +
                    J_tmp * e_a_tmp / c_J_tmp)) /
            e_a_tmp_tmp_tmp;
    J_tmp = h_a_tmp_tmp_tmp * J_tmp_tmp;
    c_J_tmp = h_a_tmp * h_a_tmp;
    d_a_tmp_tmp = 2.0 * e_a_tmp_tmp;
    e_a_tmp_tmp_tmp = i_a_tmp * i_a_tmp / c_J_tmp + 1.0;
    J[1] = 2.0 *
            ((((g_a_tmp_tmp * f_a_tmp - 2.0 * (J_tmp + b_J_tmp) * g_a_tmp) +
                b_a_tmp_tmp) /
                d_a_tmp_tmp -
            a_tmp_tmp) /
                h_a_tmp +
            ((J_tmp + c_a_tmp_tmp) + b_J_tmp) * i_a_tmp / c_J_tmp) /
            e_a_tmp_tmp_tmp;
    J_tmp = (b_J_tmp_tmp + i_a_tmp_tmp_tmp * d_J_tmp_tmp) - c_J_tmp_tmp;
    J[3] = 2.0 *
            (((2.0 * J_tmp * g_a_tmp - f_a_tmp_tmp * f_a_tmp) / d_a_tmp_tmp +
            d_a_tmp_tmp_tmp) /
                h_a_tmp -
            J_tmp * i_a_tmp / c_J_tmp) /
            e_a_tmp_tmp_tmp;
    Eigen::Matrix<double, 2, 2> J_return;
    J_return << J[0], J[2], J[1], J[3];
    return J_return;
}

/************使用************/
//mtr[4]、mtr[5]、mtr[10]、mtr[11]为脚踝驱动上下两个电机的位置；[4]、[5]为左脚，[10]、[11]为右脚
//rbt[4]、rbt[5]、rbt[10]、rbt[11]为脚踝pitch&roll；[4]、[5]为左脚，[10]、[11]为右脚
//[10]带负号原因：urdf坐标系的roll&pitch旋转方向与ankle数学建模坐标系的roll&pitch旋转方向方向不一致
//ankle数学建模坐标系的roll&pitch旋转正方向：
//左脚：坐标原点为脚踝中心，x轴向前脚掌方向，z轴向上，笛卡尔右手坐标系确定y方向，此时左脚roll&pitch旋转正方向为绕xy轴旋转正方向
//右脚：roll旋转正方向和左脚roll旋转正方向相同，pitch旋转正方向和左脚pitch旋转正方向相反
void PD::ankle_pos_map()
{
    ankle_kinematics(
        mtr_state.q[4] * info.params.motor_direction[0][4].item<int>(),
        mtr_state.q[5] * info.params.motor_direction[0][5].item<int>(),
        rbt_state.q[4],
        rbt_state.q[5]);
    ankle_kinematics(
        mtr_state.q[10] * info.params.motor_direction[0][10].item<int>(),
        mtr_state.q[11] * info.params.motor_direction[0][11].item<int>(),
        rbt_state.q[10],
        rbt_state.q[11]);
    rbt_state.q[10]*=-1;
}

void PD::ankle_vel_map()
{
    trans.ankle_J_left = ankle_J_calc(rbt_state.q[4], rbt_state.q[5]);
    trans.ankle_J_right = ankle_J_calc(rbt_state.q[10], rbt_state.q[11]);
    trans.ankle_J_left_inv = ensureFullRank(trans.ankle_J_left).inverse();
    trans.ankle_J_right_inv = ensureFullRank(trans.ankle_J_right).inverse();
    trans.ankle_J_left_T_inv = ensureFullRank(trans.ankle_J_left.transpose()).inverse();
    trans.ankle_J_right_T_inv = ensureFullRank(trans.ankle_J_right.transpose()).inverse();
    Eigen::Vector2d mtr_ankle_dq_left(
        mtr_state.dq[4] * info.params.motor_direction[0][4].item<int>(),
        mtr_state.dq[5] * info.params.motor_direction[0][5].item<int>());
    Eigen::Vector2d mtr_ankle_dq_right(
        mtr_state.dq[10] * info.params.motor_direction[0][10].item<int>(),
        mtr_state.dq[11] * info.params.motor_direction[0][11].item<int>());
    Eigen::Vector2d rbt_ankle_dq_left = trans.ankle_J_left_inv * mtr_ankle_dq_left;
    Eigen::Vector2d rbt_ankle_dq_right = trans.ankle_J_right_inv * mtr_ankle_dq_right;
    rbt_state.dq[4] = rbt_ankle_dq_left[0];
    rbt_state.dq[5] = rbt_ankle_dq_left[1];
    rbt_state.dq[10] = -rbt_ankle_dq_right[0];
    rbt_state.dq[11] = rbt_ankle_dq_right[1];
}

void PD::ankle_pos_inv_map()
{
    ankle_inverse_kinematics(
        rbt_output.target_q[4], 
        rbt_output.target_q[5], 
        mtr_output.target_q[4],
        mtr_output.target_q[5]);
    ankle_inverse_kinematics(
        -rbt_output.target_q[10], 
        rbt_output.target_q[11],
        mtr_output.target_q[10], 
        mtr_output.target_q[11]);
    mtr_output.target_q[4] *= info.params.motor_direction[0][4].item<int>();
    mtr_output.target_q[5] *= info.params.motor_direction[0][5].item<int>();
    mtr_output.target_q[10] *= info.params.motor_direction[0][10].item<int>();
    mtr_output.target_q[11] *= info.params.motor_direction[0][11].item<int>();
}