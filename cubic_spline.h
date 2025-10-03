#pragma once
#include <vector>
#include <cmath>
#include <algorithm>
#include <stdexcept>

class CubicSpline {
private:
    std::vector<double> x; // Узлы сетки
    std::vector<double> y; // Значения функции в узлах
    std::vector<double> b, c, d; // Коэффициенты сплайна

public:
    // Конструктор - построение сплайна по заданным узлам и значениям
    CubicSpline(const std::vector<double>& x_nodes, const std::vector<double>& y_values) {
        if (x_nodes.size() != y_values.size() || x_nodes.size() < 2) {
            throw std::invalid_argument("Неверные входные данные для сплайна");
        }

        x = x_nodes;
        y = y_values;

        int n = x.size() - 1; // количество интервалов

        // Векторы для прогонки
        std::vector<double> h(n), alpha(n);
        b.resize(n + 1);
        c.resize(n + 1);
        d.resize(n + 1);

        // Вычисляем шаги
        for (int i = 0; i < n; i++) {
            h[i] = x[i + 1] - x[i];
        }

        // Правые части системы
        for (int i = 1; i < n; i++) {
            alpha[i] = (3.0 / h[i]) * (y[i + 1] - y[i]) - (3.0 / h[i - 1]) * (y[i] - y[i - 1]);
        }

        // Прогоночные коэффициенты
        std::vector<double> l(n + 1), mu(n + 1), z(n + 1);
        l[0] = 1.0;
        mu[0] = 0.0;
        z[0] = 0.0;

        // Прямой ход прогонки
        for (int i = 1; i < n; i++) {
            l[i] = 2.0 * (x[i + 1] - x[i - 1]) - h[i - 1] * mu[i - 1];
            mu[i] = h[i] / l[i];
            z[i] = (alpha[i] - h[i - 1] * z[i - 1]) / l[i];
        }

        l[n] = 1.0;
        z[n] = 0.0;
        c[n] = 0.0;

        // Обратный ход прогонки
        for (int j = n - 1; j >= 0; j--) {
            c[j] = z[j] - mu[j] * c[j + 1];
            b[j] = (y[j + 1] - y[j]) / h[j] - h[j] * (c[j + 1] + 2.0 * c[j]) / 3.0;
            d[j] = (c[j + 1] - c[j]) / (3.0 * h[j]);
        }

        // Для последнего узла
        b[n] = b[n - 1] + 2.0 * c[n - 1] * h[n - 1] + 3.0 * d[n - 1] * h[n - 1] * h[n - 1];
        c[n] = c[n - 1] + 3.0 * d[n - 1] * h[n - 1];
        d[n] = d[n - 1];
    }

    // Вычисление значения сплайна в точке
    double evaluate(double point) const {
        int i = findSegment(point);
        double dx = point - x[i];
        return y[i] + b[i] * dx + c[i] * dx * dx + d[i] * dx * dx * dx;
    }

    // Вычисление первой производной сплайна
    double derivative1(double point) const {
        int i = findSegment(point);
        double dx = point - x[i];
        return b[i] + 2.0 * c[i] * dx + 3.0 * d[i] * dx * dx;
    }

    // Вычисление второй производной сплайна
    double derivative2(double point) const {
        int i = findSegment(point);
        double dx = point - x[i];
        return 2.0 * c[i] + 6.0 * d[i] * dx;
    }

private:
    // Поиск сегмента, содержащего точку
    int findSegment(double point) const {
        if (point < x[0] || point > x.back()) {
            throw std::out_of_range("Точка находится вне диапазона сплайна");
        }

        auto it = std::upper_bound(x.begin(), x.end(), point);
        return std::max(0, (int)(it - x.begin() - 1));
    }
};