#ifndef SRC_HPP
#define SRC_HPP

#include "fraction.hpp"
#include <vector>
#include <stdexcept>
#include <algorithm>

// 如果你不需要使用 matrix 类，请将 IGNORE_MATRIX 改为 0
// #define IGNORE_MATRIX 0
#define IGNORE_MATRIX 1

#if IGNORE_MATRIX

class matrix {
private:

    // m行n列的矩阵，用动态二维数组存储，每个元素是分数类实例
    int m, n;
    fraction **data;

    //****************************
    // TODO: 你可以在此添加任何需要的类成员和函数。
    //       你可以任意修改 matrix 类框架的任何类成员和函数。
    //****************************

public:

    //****************************
    // TODO: 你可以在此添加任何需要的类成员和函数。
    //       你可以任意修改 matrix 类框架的任何类成员和函数。
    //****************************

    // 默认构造函数
    matrix() {
        m = n = 0;
        data = nullptr;
    }

    // TODO: 构造函数，构建 m_*n_ 的矩阵，矩阵元素设为0。
    matrix(int m_, int n_) : m(m_), n(n_) {
        if (m < 0 || n < 0) {
            throw matrix_error();
        }
        if (m == 0 || n == 0) {
            data = nullptr;
            return;
        }
        data = new fraction *[m];
        for (int i = 0; i < m; ++i) {
            data[i] = new fraction[n];
            for (int j = 0; j < n; ++j) {
                data[i][j] = fraction(0);
            }
        }
    }

    // TODO: 拷贝构造函数，构建与 obj 完全相同的矩阵。
    matrix(const matrix &obj) : m(obj.m), n(obj.n) {
        if (m == 0 || n == 0 || obj.data == nullptr) {
            data = nullptr;
            return;
        }
        data = new fraction *[m];
        for (int i = 0; i < m; ++i) {
            data[i] = new fraction[n];
            for (int j = 0; j < n; ++j) {
                data[i][j] = obj.data[i][j];
            }
        }
    }

    // TODO: 移动拷贝构造函数。
    matrix(matrix &&obj) noexcept : m(obj.m), n(obj.n), data(obj.data) {
        obj.m = obj.n = 0;
        obj.data = nullptr;
    }

    // TODO: 析构函数。
    ~matrix() {
        if (data) {
            for (int i = 0; i < m; ++i) {
                delete[] data[i];
            }
            delete[] data;
        }
        data = nullptr;
        m = n = 0;
    }

    // TODO: 重载赋值号。
    matrix &operator=(const matrix &obj) {
        if (this == &obj) return *this;
        // 清理现有数据
        if (data) {
            for (int i = 0; i < m; ++i) {
                delete[] data[i];
            }
            delete[] data;
            data = nullptr;
        }
        m = obj.m; n = obj.n;
        if (m == 0 || n == 0 || obj.data == nullptr) {
            data = nullptr;
            return *this;
        }
        data = new fraction *[m];
        for (int i = 0; i < m; ++i) {
            data[i] = new fraction[n];
            for (int j = 0; j < n; ++j) {
                data[i][j] = obj.data[i][j];
            }
        }
        return *this;
    }

    // TODO: 重载括号，返回矩阵的第i行(1-based)、第j列(0-based)的元素的引用。如果 i、j 不合法，抛出 matrix_error 错误。
    fraction &operator()(int i, int j) {
        if (i < 1 || i > m || j < 0 || j >= n || data == nullptr) {
            throw matrix_error();
        }
        return data[i - 1][j];
    }

    // TODO: 重载乘号，返回矩阵乘法 lhs * rhs 的结果。如果 lhs 的列数与 rhs 的行数不相等，抛出 matrix_error 错误。
    friend matrix operator*(const matrix &lhs, const matrix &rhs) {
        if (lhs.n != rhs.m) {
            throw matrix_error();
        }
        if (lhs.m == 0 || lhs.n == 0 || rhs.n == 0) {
            throw matrix_error();
        }
        matrix res(lhs.m, rhs.n);
        for (int i = 0; i < lhs.m; ++i) {
            for (int k = 0; k < lhs.n; ++k) {
                fraction aik = lhs.data[i][k];
                if (aik == fraction(0)) continue;
                for (int j = 0; j < rhs.n; ++j) {
                    res.data[i][j] = res.data[i][j] + aik * rhs.data[k][j];
                }
            }
        }
        return res;
    }

    // TODO: 返回矩阵的转置。若矩阵为空，抛出 matrix_error 错误。
    matrix transposition() {
        if (m == 0 || n == 0 || data == nullptr) {
            throw matrix_error();
        }
        matrix t(n, m);
        for (int i = 0; i < m; ++i) {
            for (int j = 0; j < n; ++j) {
                t.data[j][i] = data[i][j];
            }
        }
        return t;
    }

    // TODO: 返回矩阵的行列式。建议用高斯消元实现。若矩阵不是方阵或为空，抛出 matrix_error 错误。
    fraction determination() {
        if (m == 0 || n == 0 || data == nullptr || m != n) {
            throw matrix_error();
        }
        int N = m;
        // 拷贝到临时数组
        std::vector<std::vector<fraction>> a(N, std::vector<fraction>(N));
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                a[i][j] = data[i][j];
            }
        }
        fraction det(1);
        bool sign_pos = true; // 记录行交换符号
        for (int k = 0; k < N; ++k) {
            int pivot = k;
            while (pivot < N && a[pivot][k] == fraction(0)) ++pivot;
            if (pivot == N) {
                return fraction(0);
            }
            if (pivot != k) {
                std::swap(a[pivot], a[k]);
                sign_pos = !sign_pos;
            }
            fraction pivot_val = a[k][k];
            for (int i = k + 1; i < N; ++i) {
                if (a[i][k] == fraction(0)) continue;
                fraction factor = a[i][k] / pivot_val;
                for (int j = k; j < N; ++j) {
                    a[i][j] = a[i][j] - factor * a[k][j];
                }
            }
        }
        for (int i = 0; i < N; ++i) {
            det = det * a[i][i];
        }
        if (!sign_pos) det = fraction(0) - det; // 乘以 -1
        return det;
    }
};

#endif

class resistive_network {
private:
    int interface_size, connection_size;
    std::vector<std::pair<int,int>> edges; // 0-based indices
    std::vector<fraction> resistances;
    std::vector<fraction> conductances;
    std::vector<std::vector<fraction>> laplace; // n x n

    std::vector<fraction> solve_with_ground_last(const std::vector<fraction>& current) {
        // Solve L U = I with u_n = 0 by removing last row/col
        int n = interface_size;
        int N = n - 1;
        std::vector<std::vector<fraction>> A(N, std::vector<fraction>(N, fraction(0)));
        std::vector<fraction> b(N, fraction(0));
        for (int i = 0; i < N; ++i) {
            for (int j = 0; j < N; ++j) {
                A[i][j] = laplace[i][j];
            }
            b[i] = current[i];
        }
        // Gaussian elimination
        for (int k = 0; k < N; ++k) {
            int pivot = k;
            while (pivot < N && A[pivot][k] == fraction(0)) ++pivot;
            if (pivot == N) {
                throw resistive_network_error();
            }
            if (pivot != k) {
                std::swap(A[pivot], A[k]);
                std::swap(b[pivot], b[k]);
            }
            fraction pivot_val = A[k][k];
            for (int i = k + 1; i < N; ++i) {
                if (A[i][k] == fraction(0)) continue;
                fraction factor = A[i][k] / pivot_val;
                for (int j = k; j < N; ++j) {
                    A[i][j] = A[i][j] - factor * A[k][j];
                }
                b[i] = b[i] - factor * b[k];
            }
        }
        std::vector<fraction> x(N, fraction(0));
        for (int i = N - 1; i >= 0; --i) {
            fraction sum(0);
            for (int j = i + 1; j < N; ++j) {
                sum = sum + A[i][j] * x[j];
            }
            x[i] = (b[i] - sum) / A[i][i];
        }
        // Compose full U with last element 0
        std::vector<fraction> U(n, fraction(0));
        for (int i = 0; i < N; ++i) U[i] = x[i];
        U[n-1] = fraction(0);
        return U;
    }

public:

    // TODO: 设置电阻网络。节点数量为interface_size_，接线数量为connection_size_。
    //       对于 1<=i<=connection_size_，从节点from[i-1]到节点to[i-1]有接线，对应电阻为resistance[i-1]。
    //       保证接线使得电阻网络联通，from[i-1] < to[i-1]，resitance[i-1] > 0，均合法。
    resistive_network(int interface_size_, int connection_size_, int from[], int to[], fraction resistance[])
            : interface_size(interface_size_), connection_size(connection_size_) {
        edges.resize(connection_size);
        resistances.resize(connection_size);
        conductances.resize(connection_size);
        for (int k = 0; k < connection_size; ++k) {
            int a = from[k] - 1;
            int b = to[k] - 1;
            edges[k] = {a, b};
            resistances[k] = resistance[k];
            conductances[k] = fraction(1) / resistance[k];
        }
        // Build Laplacian
        laplace.assign(interface_size, std::vector<fraction>(interface_size, fraction(0)));
        for (int k = 0; k < connection_size; ++k) {
            int a = edges[k].first;
            int b = edges[k].second;
            fraction g = conductances[k];
            laplace[a][a] = laplace[a][a] + g;
            laplace[b][b] = laplace[b][b] + g;
            laplace[a][b] = laplace[a][b] - g;
            laplace[b][a] = laplace[b][a] - g;
        }
    }

    ~resistive_network() = default;

    // TODO: 返回节点 interface_id1 和 interface_id2 (1-based)之间的等效电阻。
    //       保证 interface_id1 <= interface_id2 均合法。
    fraction get_equivalent_resistance(int interface_id1, int interface_id2) {
        int s = interface_id1 - 1;
        int t = interface_id2 - 1;
        if (s == t) return fraction(0);
        std::vector<fraction> I(interface_size, fraction(0));
        I[s] = I[s] + fraction(1);
        I[t] = I[t] - fraction(1);
        std::vector<fraction> U = solve_with_ground_last(I);
        return U[s] - U[t];
    }

    // TODO: 在给定节点电流I的前提下，返回节点id(1-based)的电压。认为节点interface_size(1-based)的电压为0。
    //       对于 1<=i<=interface_size，节点i(1-based)对应电流为 current[i-1]。
    //       保证 current 使得电阻网络有解，id < interface_size 合法。
    fraction get_voltage(int id, fraction current[]) {
        std::vector<fraction> I(interface_size, fraction(0));
        for (int i = 0; i < interface_size; ++i) {
            I[i] = current[i];
        }
        std::vector<fraction> U = solve_with_ground_last(I);
        return U[id - 1];
    }


    // TODO: 在给定节点电压U的前提下，返回电阻网络的功率。
    //       对于 1<=i<=interface_size，节点i (1-based) 对应电压为 voltage[i-1]。
    //       保证 voltage 合法。
    fraction get_power(fraction voltage[]) {
        fraction total(0);
        for (int k = 0; k < connection_size; ++k) {
            int a = edges[k].first;
            int b = edges[k].second;
            fraction du = voltage[a] - voltage[b];
            fraction du2 = du * du;
            total = total + du2 * (fraction(1) / resistances[k]);
        }
        return total;
    }
};


#endif //SRC_HPP
