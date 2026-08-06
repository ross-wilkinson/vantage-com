import { render, screen } from '@testing-library/react';
import { describe, expect, it } from 'vitest';
import { App } from './App';

describe('App', () => {
  it('renders the analyser at the root route', () => {
    render(<App />);
    expect(
      screen.getByRole('heading', { level: 1, name: 'Vantage Pose Visualizer' }),
    ).toBeInTheDocument();
  });

  it('tells the user their capture stays local, which is the core privacy promise', () => {
    render(<App />);
    expect(screen.getByText(/never uploaded/i)).toBeInTheDocument();
  });
});
