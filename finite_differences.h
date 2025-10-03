#pragma once
#include <vector>
#include <cmath>
#include <algorithm>
#include <iostream>
#include <iomanip>
#include <limits>
#include "functions.h"

class FiniteDifferences {
public:
    // Левая разностная производная
    static double leftDifference(const std::vector<double>& x, const std::vector<double>& y, double point) {
        int idx = findIndex(x, point);
        if (idx == 0) idx = 1;

        double h = x[idx] - x[idx - 1];
        return (y[idx] - y[idx - 1]) / h;
    }

    // Правая разностная производная
    static double rightDifference(const std::vector<double>& x, const std::vector<double>& y, double point) {
        int idx = findIndex(x, point);
        if (idx >= x.size() - 1) idx = x.size() - 2;

        double h = x[idx + 1] - x[idx];
        return (y[idx + 1] - y[idx]) / h;
    }

    // Центральная разностная производная
    static double centralDifference(const std::vector<double>& x, const std::vector<double>& y, double point) {
        int idx = findIndex(x, point);
        if (idx == 0 || idx >= x.size() - 1) {
            if (idx == 0) return rightDifference(x, y, point);
            else return leftDifference(x, y, point);
        }

        double h = x[idx + 1] - x[idx - 1];
        return (y[idx + 1] - y[idx - 1]) / h;
    }

    // Центральная разностная производная с произвольным шагом
    static double centralDifferenceWithStep(double point, double h) {
        return (TestFunctions::f(point + h) - TestFunctions::f(point - h)) / (2 * h);
    }

    // Левая разностная производная с произвольным шагом
    static double leftDifferenceWithStep(double point, double h) {
        return (TestFunctions::f(point) - TestFunctions::f(point - h)) / h;
    }

    // Правая разностная производная с произвольным шагом
    static double rightDifferenceWithStep(double point, double h) {
        return (TestFunctions::f(point + h) - TestFunctions::f(point)) / h;
    }

    // Подбор оптимального шага для центральных разностей
    static double findOptimalStepCentral(double point, int maxIterations = 15) {
        double exact = TestFunctions::f_prime(point);
        double optimalStep = 0.01;
        double minError = 1e10;

        for (int i = 0; i < maxIterations; i++) {
            double h = pow(10.0, -i * 0.3);
            double approx = centralDifferenceWithStep(point, h);
            double error = fabs(approx - exact);

            if (error < minError) {
                minError = error;
                optimalStep = h;
            }

            if (i > 2 && error > minError * 1.1) {
                break;
            }
        }

        return optimalStep;
    }

    // Подбор оптимального шага для левых разностей
    static double findOptimalStepLeft(double point, int maxIterations = 15) {
        double exact = TestFunctions::f_prime(point);
        double optimalStep = 0.01;
        double minError = 1e10;

        for (int i = 0; i < maxIterations; i++) {
            double h = pow(10.0, -i * 0.3);
            double approx = leftDifferenceWithStep(point, h);
            double error = fabs(approx - exact);

            if (error < minError) {
                minError = error;
                optimalStep = h;
            }

            if (i > 2 && error > minError * 1.2) {
                break;
            }
        }

        return optimalStep;
    }

    // Получить оптимальные шаги для всех методов
    static void getOptimalSteps(double point, double& h_opt_central, double& h_opt_left, double& h_opt_right) {
        h_opt_central = findOptimalStepCentral(point);
        h_opt_left = findOptimalStepLeft(point);
        h_opt_right = h_opt_left; // Обычно одинаковы для односторонних
    }

private:
    // Поиск индекса ближайшего узла
    static int findIndex(const std::vector<double>& x, double point) {
        auto it = std::lower_bound(x.begin(), x.end(), point);
        int idx = it - x.begin();

        if (idx > 0 && fabs(point - x[idx - 1]) < fabs(point - x[idx])) {
            return idx - 1;
        }
        return idx;
    }
};