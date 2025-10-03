#pragma once
#include <cmath>

class TestFunctions {
public:
    // Тестовая функция: f(x) = sin(x)
    static double f(double x) {
        return sin(x);
    }

    // Первая производная тестовой функции: f'(x) = cos(x)
    static double f_prime(double x) {
        return cos(x);
    }

    // Вторая производная тестовой функции: f''(x) = -sin(x)
    static double f_double_prime(double x) {
        return -sin(x);
    }
};