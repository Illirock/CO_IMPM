#pragma once

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include "blosum.h"

using namespace std;

using Chromosome = vector<vector<int>>;

inline mt19937 gen(random_device{}());

// Stałe regulujące GA
constexpr int POPULATION_SIZE = 40;
constexpr double CROSSOVER_RATE = 0.8;
constexpr double MUTATION_RATE = 0.3;

inline vector<string> readInstance(const string& filename) {
    vector<string> sequences;
    string line;

    filesystem::path path = filesystem::current_path() / "Instances" / filename;
    ifstream file(path);

    if (!file.is_open()) {
        cout << "ERROR: File couldnt be opened!" << endl;
        return sequences;
    }

    while (getline(file, line)) {
        if (line.substr(0, 3) == "\xEF\xBB\xBF") line.erase(0, 3);
        if (!line.empty() && line.back() == '\r') line.pop_back();

        if (!line.empty()) sequences.push_back(line);
    }

    file.close();
    return sequences;
}

inline Chromosome removeEmptyColumns(const Chromosome& chr) {
    if (chr.empty()) return chr;

    size_t rows = chr.size();       // Liczba sekwencji
    size_t cols = chr[0].size();    // Liczba kolumn w macierzy
    Chromosome cleaned(rows);       // Chromosom wyjściowy bez pustych kolumn

    for (size_t col = 0; col < cols; ++col) {
        bool hasOne = false;
        for (size_t row = 0; row < rows; ++row) {
            if (chr[row][col] == 1) {
                hasOne = true;
                break;
            }
        }
        if (hasOne) {
            for (size_t row = 0; row < rows; ++row) {
                cleaned[row].push_back(chr[row][col]);
            }
        }
    }
    return cleaned;
}

inline Chromosome generateIndividual(const vector<string>& sequences) {
    int maxSeqLength = 0; // Długość najdłuższej sekwencji w instancji
    int sumLength = 0;    // Łączna długość wszystkich sekwencji w instancji

    for (const string& seq : sequences) {
        maxSeqLength = max(maxSeqLength, static_cast<int>(seq.length()));
        sumLength += seq.length();
    }

    int h = max(1, (maxSeqLength + 4) / 5);                 // 20% długości najdłuższej sekwencji (min. 1)
    int maxExtraColumns = min(h, sumLength - maxSeqLength); // Maksymalna liczba dodatkowych kolumn

    uniform_int_distribution<int> dist(0, maxExtraColumns); // Rozkład jednostajny dodatkowych kolumn
    int L = maxSeqLength + dist(gen);                       // Początkowa liczba kolumn w macierzy

    // Pusta macierz wypełniona zerami
    Chromosome chromosome(sequences.size(), vector<int>(L, 0));

    // Losowanie pozycji jedynek dla każdego wiersza
    for (size_t i = 0; i < sequences.size(); i++) {
        vector<int> positions(L);

        for (int j = 0; j < L; j++) {
            positions[j] = j;
        }

        shuffle(positions.begin(), positions.end(), gen);

        for (size_t j = 0; j < sequences[i].length(); j++) {
            chromosome[i][positions[j]] = 1;
        }
    }

    return removeEmptyColumns(chromosome);
}

inline int calculateFitness(const Chromosome& chromosome, const vector<string>& sequences) {
    if (chromosome.empty() || chromosome[0].empty()) return 0;

    size_t k = chromosome.size();    // Liczba sekwencji
    size_t L = chromosome[0].size(); // Długość dopasowania (liczba kolumn)
    vector<size_t> p(k, 0);          // Liczba wykorzystanych liter w każdej sekwencji
    vector<char> colChars(k);        // Znaki aminokwasów i luk w bieżącej kolumnie
    int SP = 0;                      // Końcowa ocena dopasowania (Sum-of-Pairs)

    for (size_t col = 0; col < L; ++col) {
        // Odtwarzanie znaków aminokwasów i luk w bieżącej kolumnie
        for (size_t i = 0; i < k; ++i) {
            if (chromosome[i][col] == 1) {
                colChars[i] = sequences[i][p[i]];
                p[i]++;
            } else {
                colChars[i] = '-';
            }
        }

        // Ocena wszystkich par znaków w kolumnie (Sum-of-Pairs)
        for (size_t i = 0; i < k; ++i) {
            for (size_t j = i + 1; j < k; ++j) {
                SP += blosum::score(colChars[i], colChars[j]);
            }
        }
    }

    return SP;
}

inline vector<Chromosome> generatePopulation(const vector<string>& sequences, int populationSize) {
    vector<Chromosome> population;

    for (int i = 0; i < populationSize; i++) {
        population.push_back(generateIndividual(sequences));
    }

    return population;
}

inline int tournamentSelection(const vector<Chromosome>& population, const vector<int>& fitness) {
    int n = static_cast<int>(population.size()); // Rozmiar populacji
    if (n <= 1) return 0;

    uniform_int_distribution<int> dist(0, n - 1); // Rozkład jednostajny osobników w populacji

    // Losowanie dwóch różnych osobników do turnieju
    int individual1 = dist(gen);
    int individual2;
    do {
        individual2 = dist(gen);
    } while (individual2 == individual1);

    // Wyłanianie zwycięzcy turnieju
    if (fitness[individual1] > fitness[individual2]) return individual1;
    if (fitness[individual2] > fitness[individual1]) return individual2;

    uniform_int_distribution<int> coin(0, 1);
    return coin(gen) == 0 ? individual1 : individual2;
}

inline Chromosome crossover(const Chromosome& parent1, const Chromosome& parent2) {
    int rows = static_cast<int>(parent1.size());                // Liczba sekwencji
    int parent1Length = static_cast<int>(parent1[0].size());    // Liczba kolumn pierwszego rodzica
    int parent2Length = static_cast<int>(parent2[0].size());    // Liczba kolumn drugiego rodzica

    if (parent1Length < 2) return parent1;                   // Warunek krzyżowania się rodziców

    // Rozkład jednostajny definiujące miejsce cięcia u pierwszego rodzica
    uniform_int_distribution<int> dist(1, parent1Length - 1);
    int cut = dist(gen);

    Chromosome child(rows);          // Chromosom potomny
    vector<int> used(rows, 0); // Liczba jedynek wykorzystanych z pierwszego rodzica

    // Kopiowanie początku pierwszego rodzica
    for (int i = 0; i < rows; i++) {
        for (int j = 0; j < cut; j++) {
            child[i].push_back(parent1[i][j]);
            if (parent1[i][j] == 1) {
                used[i]++;
            }
        }
    }

    // Usuwanie wykorzystanych aminokwasów z kopii drugiego rodzica
    Chromosome suffix = parent2;
    for (int i = 0; i < rows; i++) {
        int removed = 0;
        for (int j = 0; j < parent2Length && removed < used[i]; j++) {
            if (suffix[i][j] == 1) {
                suffix[i][j] = 0;
                removed++;
            }
        }
    }

    // Doklejanie niepustych kolumn drugiego rodzica do potomka
    for (int col = 0; col < parent2Length; col++) {
        bool hasOne = false;
        for (int row = 0; row < rows; row++) {
            if (suffix[row][col] == 1) {
                hasOne = true;
                break;
            }
        }

        if (hasOne) {
            for (int row = 0; row < rows; row++) {
                child[row].push_back(suffix[row][col]);
            }
        }
    }

    return child;
}

inline void shiftGapMutation(Chromosome& chromosome) {
    if (chromosome.empty() || chromosome[0].empty()) return;

    int rows = static_cast<int>(chromosome.size());    // Liczba sekwencji
    int cols = static_cast<int>(chromosome[0].size()); // Liczba kolumn w macierzy

    // Rozkład jednostajny decydujący, który wiersz ulegnie mutacji
    uniform_int_distribution<int> rowIndex(0, rows - 1);
    int row = rowIndex(gen);

    vector<int> gapPositions; // Indeksy luk w sekwencji
    vector<int> aminoAcidPositions;  // Indeksy aminokwasów w sekwencji
    for (int col = 0; col < cols; ++col) {
        (chromosome[row][col] == 0 ? gapPositions : aminoAcidPositions).push_back(col);
    }
    if (gapPositions.empty() || aminoAcidPositions.empty()) return;

    // Rozkłady jednostajne decydujące która luka i aminokwas zamieniaja się miejscem w sekwencji
    uniform_int_distribution<int> gapSwapIndex(0, static_cast<int>(gapPositions.size()) - 1);
    uniform_int_distribution<int> aminoAcidSwapIndex(0, static_cast<int>(aminoAcidPositions.size()) - 1);

    int gapCol = gapPositions[gapSwapIndex(gen)];
    int aminoAcidCol = aminoAcidPositions[aminoAcidSwapIndex(gen)];

    swap(chromosome[row][gapCol], chromosome[row][aminoAcidCol]);

    chromosome = removeEmptyColumns(chromosome);
}

inline void insertGapMutation(Chromosome& chromosome) {
    if (chromosome.empty() || chromosome[0].empty()) return;

    int rows = static_cast<int>(chromosome.size());    // Liczba sekwencji
    int cols = static_cast<int>(chromosome[0].size()); // Liczba kolumn w macierzy

    // Rozkład jednostajny decydujący o pozycji wstawienia nowej luki
    uniform_int_distribution<int> gapInsertIndex(0, cols);

    // Wstawienie jednej luki w losowym miejscu każdego wiersza
    for (int row = 0; row < rows; ++row) {
        int gap = gapInsertIndex(gen);
        chromosome[row].insert(chromosome[row].begin() + gap, 0);
    }

    chromosome = removeEmptyColumns(chromosome);
}

inline void mutate(Chromosome& chromosome) {
    // Rozkład jednostajny decydujący o rodzaju mutacji
    uniform_real_distribution<double> dist(0.0, 1.0);
    dist(gen) < 0.8 ? shiftGapMutation(chromosome) : insertGapMutation(chromosome);
}

inline bool validateChromosome(const Chromosome& chromosome, const vector<string>& sequences) {
    if (chromosome.empty() || chromosome[0].empty() || chromosome.size() != sequences.size()) return false;

    size_t rows = chromosome.size();    // Liczba sekwencji
    size_t cols = chromosome[0].size(); // Liczba kolumn w macierzy

    // Walidacja chromosomu: długość wierszy, poprawność bitów oraz liczba aminokwasów
    for (size_t i = 0; i < rows; ++i) {
        if (chromosome[i].size() != cols) return false;

        size_t onesCount = 0;
        for (size_t j = 0; j < cols; ++j) {
            if (chromosome[i][j] != 0 && chromosome[i][j] != 1) return false;

            if (chromosome[i][j] == 1) onesCount++;
        }

        if (onesCount != sequences[i].length()) return false;
    }

    // Walidacja chromosomu: brak pustych kolumn
    for (size_t col = 0; col < cols; ++col) {
        bool hasOne = false;
        for (size_t row = 0; row < rows; ++row) {
            if (chromosome[row][col] == 1) {
                hasOne = true;
                break;
            }
        }

        if (!hasOne) return false;
    }

    return true;
}