#pragma once
#include <vector>
#include <cmath>
#include <stdexcept>

class GridGenerator {
public:
    // Регулярная равномерная сетка
    static std::vector<double> generateUniformGrid(double a, double b, int segments) {
        std::vector<double> grid;
        double step = (b - a) / segments;

        for (int i = 0; i <= segments; i++) {
            grid.push_back(a + i * step);
        }

        return grid;
    }

    // Адаптивная сетка с коэффициентом разрядки r
    static std::vector<double> generateAdaptiveGrid(double a, double b, int segments, double r) {
        std::vector<double> grid;
        grid.push_back(a);

        double totalLength = b - a;
        double h1;

        if (fabs(r - 1.0) < 1e-10) {
            // Если r = 1, то равномерная сетка
            h1 = totalLength / segments;
            for (int i = 1; i <= segments; i++) {
                grid.push_back(a + i * h1);
            }
        }
        else {
            // Вычисляем первый шаг из суммы геометрической прогрессии
            h1 = totalLength * (1 - r) / (1 - pow(r, segments));

            double current = a;
            double currentStep = h1;

            for (int i = 0; i < segments; i++) {
                current += currentStep;
                grid.push_back(current);
                currentStep *= r;
            }

            // Корректируем последнюю точку
            grid[grid.size() - 1] = b;
        }

        return grid;
    }
};