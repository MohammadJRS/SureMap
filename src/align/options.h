/**
 * @file    options.h
 */
#pragma once

#include <string>

void printUsage(const char* program);

/**
 * Parse argv into the global Options.  On success `refPath` and `queryPath`
 * receive the two positional arguments; on any error the usage text is printed
 * and the process exits.
 */
void parseOptions(int argc, char** argv, std::string& refPath, std::string& queryPath);

/** Echo the resolved options to stderr. */
void printOptions();
