// react-router v8, not react-router-dom: the DOM bindings were folded into the
// core package in v8, and the 7.x line ends on an unpatched advisory.
import { HashRouter, Route, Routes } from 'react-router';
import { AnalyserPage } from '../pages/AnalyserPage.tsx';

/*
 * HashRouter, not BrowserRouter. GitHub Pages serves static files only, so a
 * deep link like /vantage-com/methodology would 404 before React ever loads.
 * Hash routes never reach the server as a path, so they survive a hard refresh
 * and a shared link without any 404.html redirect shim.
 */
export function App() {
  return (
    <HashRouter>
      <Routes>
        <Route path="/" element={<AnalyserPage />} />
      </Routes>
    </HashRouter>
  );
}
