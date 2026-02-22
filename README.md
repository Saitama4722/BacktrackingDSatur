BacktrackingDSatur
🇷🇺 Описание (Russian)

BacktrackingDSatur — это реализация точного алгоритма раскраски графа на основе метода поиска с возвратом (backtracking) с использованием эвристики DSatur (Degree of Saturation).

Проект предназначен для исследования и тестирования алгоритмов точной раскраски графов, включая возможность распараллеливания с использованием MPI для обработки больших графов (150K+ вершин и более).

Основные возможности

Точный алгоритм раскраски графа

Использование эвристики DSatur

Поддержка поиска с возвратом (backtracking)

Возможность распараллеливания через MPI

Работа с текстовыми файлами графов

Логирование результатов

Структура проекта

bkdmain.cpp — основной исполняемый модуль

bktdsat.cpp / .h — реализация алгоритма DSatur + backtracking

graph.cpp / .h — структура и обработка графа

maxclique.cpp / .h — вычисление нижней границы через максимальную клику

colorrtns.cpp / .h — вспомогательные функции раскраски

Makefile — сборка проекта

Сборка

Linux / WSL:

make

MPI-версия:

mpirun -np <N> ./BacktrackingDSatur graph.txt

где <N> — количество процессов.

Формат входного файла

Граф задаётся текстовым файлом со списком рёбер.

🇬🇧 Description (English)

BacktrackingDSatur is an implementation of an exact graph coloring algorithm based on the backtracking method combined with the DSatur (Degree of Saturation) heuristic.

The project is designed for studying and testing exact graph coloring algorithms, including parallel execution using MPI for handling large-scale graphs (150K+ vertices and more).

Key Features

Exact graph coloring algorithm

DSatur heuristic

Backtracking search

MPI-based parallelization support

Text-based graph input

Result logging

Project Structure

bkdmain.cpp — main executable module

bktdsat.cpp / .h — DSatur + backtracking implementation

graph.cpp / .h — graph structure and processing

maxclique.cpp / .h — lower bound computation via maximum clique

colorrtns.cpp / .h — coloring utilities

Makefile — build configuration

Build

Linux / WSL:

make

MPI version:

mpirun -np <N> ./BacktrackingDSatur graph.txt

where <N> is the number of processes.

Input Format

The graph is provided as a text file containing an edge list.
