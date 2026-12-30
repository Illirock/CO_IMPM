#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <random>
#include <string>
#include <vector>
#include "blosum.h"

using namespace std;

typedef vector<vector<int>> Chromosome;

mt19937 gen(random_device{}());

constexpr int POPULATION_SIZE = 40;

vector<string> readInstance(const string& filename) {
    vector<string> sequences;
    string line;

    filesystem::path path = filesystem::current_path()/ "Instances" / filename;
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

Chromosome generateIndividual(const vector<string>& sequences) {
    int maxSeqLength = 0; // Długość najdłuższej sekwencji w instancji
    int sumLength = 0;    // Łączna długość wszystkich sekwencji w instancji

    for (const string& seq : sequences) {
        maxSeqLength = max(maxSeqLength, static_cast<int>(seq.length()));
        sumLength += seq.length();
    }

    int h = max(1, (maxSeqLength + 4) / 5);                 // 20% długości najdłuższej sekwencji (min. 1)
    int maxExtraColumns = min(h, sumLength - maxSeqLength); // Maksymalna liczba dodatkowych kolumn

    uniform_int_distribution<int> dist(0, maxExtraColumns); // Rozkład jednostajny dodatkowych kolumn
    int L = maxSeqLength + dist(gen);                          // Początkowa liczba kolumn w macierzy

    // Pusta macierz wypełniona zerami
    Chromosome chromosome(sequences.size(), vector<int>(L, 0));

    // Losowanie pozycji jedynek dla każdego wiersza
    for (int i = 0; i < sequences.size(); i++) {
        vector<int> positions(L);

        for (int j = 0; j < L; j++) {
            positions[j] = j;
        }

        shuffle(positions.begin(), positions.end(), gen);

        for (int j = 0; j < sequences[i].length(); j++) {
            chromosome[i][positions[j]] = 1;
        }
    }

    // Usuwanie kolumn składających się z samych zer
    Chromosome finalChromosome(sequences.size());

    for (int col = 0; col < L; col++) {
        bool hasOne = false;

        for (int row = 0; row < sequences.size(); row++) {
            if (chromosome[row][col] == 1) {
                hasOne = true;
                break;
            }
        }

        if (hasOne) {
            for (int row = 0; row < sequences.size(); row++) {
                finalChromosome[row].push_back(chromosome[row][col]);
            }
        }
    }

    return finalChromosome;
}

int calculateFitness(const Chromosome& chromosome, const vector<string>& sequences) {
    if (chromosome.empty() || chromosome[0].empty()) return 0;

    size_t k = chromosome.size();    // Liczba sekwencji
    size_t L = chromosome[0].size(); // Długość dopasowania (liczba kolumn)
    vector<size_t> p(k, 0); // Liczba wykorzystanych liter w każdej sekwencji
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

vector<Chromosome> generatePopulation(const vector<string>& sequences, int populationSize) {
    vector<Chromosome> population;

    for (int i = 0; i < populationSize; i++) {
        population.push_back(generateIndividual(sequences));
    }

    return population;
}

int tournamentSelection(const vector<Chromosome>& population, const vector<int>& fitness)
{
    int n = static_cast<int>(population.size());        // Rozmiar populacji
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

Chromosome crossover(const Chromosome& parent1, const Chromosome& parent2) {

    int rows = parent1.size();
    int length1 = parent1[0].size();
    int length2 = parent2[0].size();

    // Losowanie punktu ciecia
    if (length1 < 2) return parent1;

    uniform_int_distribution<int> dist(1, length1 - 1);
    int cut = dist(gen);

    // Tworzenie potomka
    Chromosome child(rows);

    // Liczba jedynek wykorzystanych z pierwszego rodzica
    vector<int> used(rows, 0);

    // Kopiowanie poczatku pierwszego rodzica
    for (int i = 0; i < rows; i++) {

        for (int j = 0; j < cut; j++) {
            child[i].push_back(parent1[i][j]);

            if (parent1[i][j] == 1) {
                used[i]++;
            }
        }
    }

    // Kopia drugiego rodzica
    Chromosome suffix = parent2;

    // Usuwanie pierwszych wykorzystanych aminokwasow
    for (int i = 0; i < rows; i++) {

        int removed = 0;

        for (int j = 0; j < length2 && removed < used[i]; j++) {

            if (suffix[i][j] == 1) {
                suffix[i][j] = 0;
                removed++;
            }
        }
    }

    // Doklejanie pozostalych kolumn drugiego rodzica
    for (int col = 0; col < length2; col++) {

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

int main() {
    string filename;

    cout << "Enter the name of the instance: ";
    cin >> filename;

    filename += ".txt";

    vector<string> sequences = readInstance(filename);

    cout << endl << "Number of sequences: " << sequences.size() << endl;

    for (const string& sequence : sequences) {
        cout << sequence << endl;
    }

    vector<Chromosome> population = generatePopulation(sequences, POPULATION_SIZE);

    cout << endl << "Population size: " << population.size() << endl;

    for (int i = 0; i < population.size(); i++) {
        int fitness = calculateFitness(population[i], sequences);

        cout << "Individual " << i + 1 << " | Fitness: " << fitness << endl;
    }

    vector<int> fitness(population.size());
    for (size_t i = 0; i < population.size(); i++) {
        fitness[i] = calculateFitness(population[i], sequences);
    }

    int parent1 = tournamentSelection(population, fitness);
    int parent2;
    do {
        parent2 = tournamentSelection(population, fitness);
    } while (parent1 == parent2);

    cout << endl << "Choosen parents: " << parent1 + 1 << " (fitness: " << fitness[parent1] << ") and "
    << parent2 + 1 << " (fitness: " << fitness[parent2] << ")" << endl;

    // Krzyzowanie rodzicow
    Chromosome child = crossover(population[parent1], population[parent2]);

    // Obliczanie fitness potomka
    int childFitness = calculateFitness(child, sequences);

    // Wyswietlanie wyniku
    cout << endl << "Child fitness: " << childFitness << endl;

    cout << endl << "Child chromosome:" << endl;

    for (const auto& row : child) {
        for (int bit : row) {
            cout << bit << " ";
        }
        cout << endl;
    }
}