# C++ Coding Guidelines

- **Keep it simple.** Prefer straightforward, readable, and concise code. Avoid overengineering, unnecessary abstractions, design patterns, and additional layers of indirection.
- **Allow duplication when it improves clarity.** Do not introduce a shared function or class solely to eliminate a few repeated lines.
- **Make minimal changes.** Modify only what is necessary to accomplish the requested task. Leave unrelated code untouched.
- **Preserve the structure of `main()` and the top-level abstraction.** Never change either without the user's explicit permission. Adding a scenario does not grant permission to change how scenarios are selected or how the main loop is organized.
- **Do not refactor unless explicitly requested.** Do not reorganize code, rename variables, restructure classes, or change existing interfaces without a clear need arising from the task.
- **Avoid unnecessary exception handling.** Do not introduce `try-catch` blocks unless exceptions can be meaningfully handled or recovery is required.
- **Avoid excessive defensive programming.** Do not add redundant validation, null checks, bounds checks, or fallback mechanisms for conditions already guaranteed by the surrounding code. Retain checks necessary for correctness and safety.
- **Avoid premature generalization.** Solve the actual problem rather than hypothetical future use cases.
- **Follow the existing code style.** Preserve naming conventions, formatting, architecture, and programming idioms already used in the project.
- **Avoid unnecessary dependencies.** Do not introduce new libraries, helper classes, or utility functions when a simple implementation is sufficient.
- **Keep comments meaningful.** Explain non-obvious logic and decisions rather than restating what the code does.

Prioritize simplicity, clarity, and correctness over architectural elegance, excessive robustness, or hypothetical extensibility. Do not make unsolicited improvements. If you identify an unrelated issue, mention it separately instead of modifying the code.

### Abstraction and Simplicity

- Keep high-level code as simple, concise, and readable as possible.
- High-level functions should express the core algorithm, not implementation details.
- Maintain a consistent level of abstraction within each function.
- Encapsulate implementation-specific branching and technical details at lower levels.
- Keep branches and loops at the high level only when they represent essential algorithmic logic.
- Avoid speculative generalization, unnecessary defensive checks, fallback mechanisms, and hypothetical use cases.
- Do not introduce additional abstraction layers merely for the sake of abstraction.
- Prefer straightforward, mathematically transparent code over excessive flexibility and defensive programming.
