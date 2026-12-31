#include <iostream>
#include <string>
#include <vector>
#include "ga_functions.h"

using namespace std;

int main() {
    string filename;

    cout << "Enter the name of the instance: ";
    cin >> filename;

    filename += ".txt";

    vector<string> sequences = readInstance(filename);
    if (sequences.empty()) return 1;

    cout << endl << "Number of sequences: " << sequences.size() << endl;
    for (const string& sequence : sequences) {
        cout << sequence << endl;
    }

    // Populacja i fitness
    vector<Chromosome> population = generatePopulation(sequences, POPULATION_SIZE);
    cout << endl << "Population size: " << population.size() << endl;

    vector<int> fitness(population.size());
    for (size_t i = 0; i < population.size(); ++i) {
        fitness[i] = calculateFitness(population[i], sequences);
        cout << "Individual " << i + 1 << " | Fitness: " << fitness[i] << "\n";
    }

    // Turniej
    int parent1 = tournamentSelection(population, fitness);
    int parent2;
    do {
        parent2 = tournamentSelection(population, fitness);
    } while (parent1 == parent2);

    cout << endl << "Chosen parents: " << parent1 + 1 << " (fitness: " << fitness[parent1] << ") and "
         << parent2 + 1 << " (fitness: " << fitness[parent2] << ")" << endl;

    // Crossover
    Chromosome child = crossover(population[parent1], population[parent2]);
    int childFitness = calculateFitness(child, sequences);

    cout << endl << "Child fitness: " << childFitness << endl;
    cout << endl << "Child chromosome:" << endl;
    for (const auto& row : child) {
        for (int bit : row) {
            cout << bit << " ";
        }
        cout << endl;
    }

    // Mutacja
    mutate(child);
    cout << "\nIs valid: " << (validateChromosome(child, sequences) ? "YES" : "NO") << endl;

    return 0;
}